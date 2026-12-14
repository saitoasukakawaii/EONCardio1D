#!/usr/bin/env python3
"""Exercise rejection of incomplete or corrupted benchmark receipts."""
import csv
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from audit_branching_pc import AuditError, COLUMNS, audit_bytes


# Synthetic audit fixtures, not numerical results. Counts are independently
# listed rather than obtained from the auditor's tree/count helpers.
CASES = (
    ("binary_tree", 1, 3, 2, 1, 6),
    ("binary_tree", 3, 15, 8, 7, 42),
    ("binary_tree", 6, 127, 64, 63, 378),
    ("ternary_tree", 1, 4, 3, 1, 8),
    ("ternary_tree", 2, 13, 9, 4, 32),
    ("ternary_tree", 4, 121, 81, 40, 320),
)


def fixture(repeats=1):
    result = []
    for topology, depth, vessels, leaves, junctions, endpoints in CASES:
        pcs = ["cellJacobi", "vesselTridiagonal", "vesselSchur", "junctionSparseSchur"]
        if endpoints <= 256:
            pcs.insert(3, "junctionSchur")
        for ratio in (0.5, 2):
            for repeat in range(repeats):
                for pc in pcs:
                    sparse = pc == "junctionSparseSchur"
                    result.append(dict(zip(COLUMNS, map(str, (
                        topology, depth, vessels, leaves, leaves + 1, junctions,
                        5 * vessels, 10 * vessels + 6, 0.001 * ratio, 0.001, ratio,
                        repeat, pc, endpoints if sparse else 0,
                        3 * endpoints if sparse else 0, 5 * endpoints if sparse else 0,
                        endpoints if sparse else 0, 7, 10, 9,
                        1.25 + repeat, 2.5 + repeat, 0.75, 1.5, 1e-10, 1e-9,
                        1e-16 if endpoints <= 256 else "", 1e-16, 1,
                    )))))
    return result


def encode(rows, columns=COLUMNS):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=columns)
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode("utf-8")


class BranchingAuditTests(unittest.TestCase):
    def test_complete_smoke_and_extended(self):
        for mode, repeats, expected in (("smoke", 1, 56), ("extended", 3, 168)):
            with self.subTest(mode=mode):
                report = audit_bytes(encode(fixture(repeats)), mode)
                self.assertTrue(report["accepted"])
                self.assertEqual((report["samples"], report["cases"]), (expected, 12))
                self.assertEqual(report["max_endpoint_rows"], 378)
                self.assertTrue(report["timings_are_observations"])
                self.assertEqual(len(report["csv_sha256"]), 64)
                self.assertEqual(report["results"][0]["preconditioners"][0]["setup_ms_median"],
                                 1.25 if repeats == 1 else 2.25)

    def test_missing_duplicate_and_wrong_mode(self):
        rows = fixture()
        for bad, mode in ((rows[:-1], "smoke"), (rows + [rows[0]], "smoke"),
                          ([rows[0]] + rows[:-1], "smoke"), (rows, "extended")):
            with self.subTest(count=len(bad), mode=mode), self.assertRaises(AuditError):
                audit_bytes(encode(bad), mode)

    def test_corrupted_numeric_and_structural_fields(self):
        mutations = (
            ("relative_residual", "nan"), ("relative_solution_error", "inf"),
            ("relative_residual", "2.1e-9"), ("relative_solution_error", "5.1e-6"),
            ("inventory_jvp_error", "5.1e-12"), ("inventory_jvp_error", "-1e-16"),
            ("setup_ms", "-1"), ("solve_ms", "inf"), ("checkpoint_unchanged", "0"),
            ("ports", "4"), ("junctions", "2"), ("dofs", "35"), ("cells", "16"),
            ("depth", "1.0"), ("iterations", "0"), ("iterations", "481"),
            ("inverse_calls", "9"), ("jvp_calls", "2"), ("repeat", "1"),
            ("dt_s", "0"), ("committed_cfl_dt_s", "-1"),
            ("dt_over_committed_cfl", "1"), ("dense_comparison_error", ""),
            ("dense_comparison_error", "3e-10"), ("endpoint_rows", "6"),
            ("topology", "chain"), ("pc", "unrecognized"),
        )
        for field, value in mutations:
            with self.subTest(field=field, value=value), self.assertRaises(AuditError):
                rows = fixture()
                rows[0][field] = value
                audit_bytes(encode(rows))

    def test_sparse_stats_and_large_dense_claim(self):
        for field, value in (("endpoint_rows", "5"), ("local_solves", "5"),
                             ("reduced_entries", "5"), ("factor_entries", "2000001")):
            with self.subTest(field=field), self.assertRaises(AuditError):
                rows = fixture()
                next(row for row in rows if row["pc"] == "junctionSparseSchur")[field] = value
                audit_bytes(encode(rows))
        rows = fixture()
        next(row for row in rows if row["vessels"] == "127")["dense_comparison_error"] = "0"
        with self.assertRaises(AuditError):
            audit_bytes(encode(rows))

    def test_changed_frozen_context_is_rejected(self):
        for changes in ({"dt_s": "0.001", "committed_cfl_dt_s": "0.002"},
                        {"dense_comparison_error": "2e-16"}, {"inventory_jvp_error": "2e-16"}):
            with self.subTest(changes=changes), self.assertRaises(AuditError):
                rows = fixture()
                rows[1].update(changes)
                audit_bytes(encode(rows))

    def test_schema_and_encoding_fail_closed(self):
        good = encode(fixture())
        malformed = (
            b"", good.replace(b"topology,depth", b"topology,topology", 1),
            good.replace(b"binary_tree,1,3", b"binary_tree,1,3,extra", 1),
            good.replace(b"binary_tree,1,3", b"binary_tree,1", 1),
            good.replace(b"binary_tree", b"\xff", 1),
        )
        for data in malformed:
            with self.subTest(prefix=data[:30]), self.assertRaises((AuditError, csv.Error)):
                audit_bytes(data)

    def test_repeated_structural_counts_must_match(self):
        rows = fixture(3)
        sample = next(row for row in rows if row["pc"] == "junctionSparseSchur" and row["repeat"] == "1")
        sample["factor_entries"] = str(int(sample["factor_entries"]) + 1)
        with self.assertRaises(AuditError):
            audit_bytes(encode(rows), "extended")

    def test_cli_replaces_stale_pass_receipt_on_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            source, output = Path(tmp) / "raw.csv", Path(tmp) / "audit.json"
            source.write_bytes(encode(fixture()))
            command = [sys.executable, str(Path(__file__).with_name("audit_branching_pc.py")),
                       str(source), "--json", str(output)]
            first = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(first.returncode, 0, first.stderr)
            self.assertTrue(json.loads(output.read_text())["accepted"])
            source.write_bytes(encode(fixture()[:-1]))
            second = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(second.returncode, 1, second.stderr)
            self.assertFalse(json.loads(output.read_text())["accepted"])


if __name__ == "__main__":
    unittest.main()
