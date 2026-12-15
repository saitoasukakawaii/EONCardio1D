"""Create a 0.5 ms startup test for a full ADAN native finite-volume network."""

import json
import sys
from pathlib import Path

import numpy as np
import yaml


def pulse(src, out):
    meta = json.loads((src / "scope.json").read_text())
    if meta["case"] != "adan4041":
        raise ValueError("expected ADAN4041")
    t = 0.0005
    spec = yaml.safe_load((src / "case.yaml").read_text())
    spec.update(cycles=1, samples_per_cycle=20)
    out.mkdir(parents=True, exist_ok=False)
    network = (src / "network.yaml").read_text()
    if network.count("Period: 1.0\n") != 1:
        raise ValueError("unexpected period")
    (out / "network.yaml").write_text(
        network.replace("Period: 1.0\n", f"Period: {t}\n")
    )
    (out / "case.yaml").write_text(yaml.safe_dump(spec, sort_keys=False))
    np.savetxt(out / "inflow.dat", [[0, 0], [t / 2, 1e-5], [t, 0]])
    meta.update(inlet="triangular pulse, 10 mL/s peak", scope="startup only")
    (out / "scope.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    pulse(Path(sys.argv[1]), Path(sys.argv[2]))
