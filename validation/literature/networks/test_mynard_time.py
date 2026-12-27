"""Local integration test. Use a preprocessed, hash-checked pair of tables."""

import argparse
import csv
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from mynard_closed import prepare
from mynard_fit import perturb
from mynard_validate import audit


def check_case(folder, fig, exe):
    with TemporaryDirectory() as temp:
        root = Path(temp)
        grid = root / "grid"
        prepare(folder, grid, 0.01)
        base = grid / "network.dat"
        cfg = json.loads((grid / "topology.json").read_text())
        if cfg["cells"] != 2992 or cfg["layers"] != 24:
            raise ValueError("grid")
        with (grid / "layers.csv").open() as f:
            layers = list(csv.DictReader(f))
        for k in range(3):
            for j in range(3):
                weight = sum(
                    float(r["territory_weight"])
                    for r in layers
                    if int(r["region"]) == k
                    and abs(float(r["depth"]) - (j + 0.5) / 3) < 1.0e-7
                )
                np.testing.assert_allclose(weight, 1)
        alt = root / "alt.dat"
        perturb(grid, [0.7, 0.5, 120.0], alt)

        def stored(path):
            lines = path.read_text().splitlines()
            arr = np.loadtxt(lines[1 : 1 + cfg["nodes"]])
            return arr[:, 0] @ arr[:, 1]

        np.testing.assert_allclose(stored(alt) - stored(base), 120.0, atol=1.0e-9)

        def run(path, mode="erratum", ok=False):
            res = subprocess.run(
                [exe.resolve(), path, root / "raw", "2", "3200", "0", "1", mode],
                capture_output=True,
                text=True,
                check=False,
                timeout=90,
            )
            if (res.returncode == 0) != ok:
                raise AssertionError(res.stderr)

        bad = root / "bad.dat"
        lines = base.read_text().splitlines()
        row = lines[-2].split()
        row[-1] = "2000000000"
        lines[-2] = " ".join(row)
        bad.write_text("\n".join(lines) + "\n")
        run(bad)
        run(base, "bad")
        run(base, ok=True)
        run(base)  # prevent overwriting an existing run
        audit(root / "raw", fig, root / "score")
        c = root / "raw" / "transfers.csv"
        lines = c.read_text().splitlines()
        lines[1] = lines[1].rsplit(",", 1)[0] + ",1000"
        c.write_text("\n".join(lines) + "\n")
        try:
            audit(root / "raw", fig, root / "invalid")
        except ValueError as exc:
            if "ledger" not in str(exc) and "balance" not in str(exc):
                raise
        else:
            raise AssertionError("corrupted transfer accepted")
        print(
            "Passed layer weights, volume perturbation, bad site, bad mode, two beats, no overwrite, and corrupted transfer checks."
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ["folder", "fig", "exe"]:
        p.add_argument(k, type=Path)
    check_case(**vars(p.parse_args()))
