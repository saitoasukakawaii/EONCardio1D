"""ADAN56 author ZIP, original strict native workflow, no waveform phase fit."""

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from cases import B6, check

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import audit_boileau as audit
import prepare_boileau as prep


def comparison(src, case, raw):
    check(src, B6)
    report = audit.native(case, raw)
    meta = json.loads((case / "mapping.json").read_text())
    if meta["archive_sha256"] != B6 or (
        meta["geometry_count"],
        meta["load_count"],
        meta["site_count"],
    ) != (77, 31, 12):
        raise ValueError("B6 provenance")
    arc = prep.Archive(src, adan56_only=True)
    for item in meta["references"]:
        if item["source"] != arc.receipt(6, "NumData/" + item["method"] + ".txt"):
            raise ValueError("B6 source descriptor")
    if len(report["channels"]) != 48:
        raise ValueError("B6 requires 12 sites x two fields x two reference methods")
    # Additional comparisons only. Keep the pre-existing two-method gate unchanged.
    data = np.genfromtxt(
        raw / "waveforms.csv", delimiter=",", names=True, deletechars=""
    )
    data = data[data["cycle"] == 24]
    if len(data) != 1001:
        raise ValueError("need 24 beats and a 1 ms sampling interval")
    other = []
    for method in ("LCG", "McC", "FEM", "STM"):
        for channel, scale in [("P", 1e3), ("Q", 1e-6)]:
            ref = arc.arr(6, "NumData/" + method + "_" + channel + ".txt", 13)
            # All authors have samples on [9.001, 9.999]. Record coverage explicitly.
            t = ref[:, 0]
            select = (t >= 9 - 1e-10) & (t < 10 - 1e-10)
            for i, (label, _) in enumerate(prep.ADAN):
                y = np.interp(
                    t[select] - 9, data["phase_s"], data[label + "_" + channel]
                )
                other.append(
                    dict(
                        reference=method,
                        site=label,
                        kind=channel,
                        samples=int(select.sum()),
                        metrics=prep.table_metrics(
                            ref[select, i + 1] * scale, y, channel
                        ),
                    )
                )
    report.update(
        dx_m=meta["dx_target_m"],
        cells=meta["cells"],
        author_archive_sha256=B6,
        supplementary_comparisons=other,
    )
    return report


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("zip", type=Path)
    cli.add_argument("exe", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--mm", type=int, choices=[2, 5, 10], required=True)
    a = cli.parse_args()
    check(a.zip, B6)
    a.output.mkdir(parents=True, exist_ok=False)
    case, raw = a.output / "case", a.output / "native"
    prep.prepare(prep.Archive(a.zip, adan56_only=True), 6, case, a.mm * 0.001)
    with (a.output / "native.log").open("w") as log:
        subprocess.run(
            [a.exe.resolve(), case / "case.yaml", raw],
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )
    report = comparison(a.zip, case, raw)
    report["binary_sha256"] = hashlib.sha256(a.exe.read_bytes()).hexdigest()
    (a.output / "comparison.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    if not report["pass"]:
        raise SystemExit("B6 gate failed")


if __name__ == "__main__":
    main()
