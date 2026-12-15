"""Validate a prepared dataset without rerunning long trajectories."""

import argparse
import json
from pathlib import Path
import tempfile
import yaml
import cases
from closed import circuit
from pulse import pulse


def verify(data, archive, configs):
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for name, n, m in [
            ("adan86", 103, 43),
            ("adan218", 235, 95),
            ("pwdb", 116, 46),
            ("reymond", 103, 47),
            ("adan4041", 4041, 1471),
        ]:
            folder = tmp / name
            cases.generate(data, name, folder, archive, 12, 0.01, configs=configs)
            spec = yaml.safe_load((folder / "case.yaml").read_text())
            net = yaml.load(
                (folder / "network.yaml").read_text(),
                Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader),
            )["network"]
            meta = json.loads((folder / "scope.json").read_text())
            loads = {v["node"] for v in spec["loads"]}
            if (
                len(net) != n
                or len(loads) != m
                or loads != {v["tn"] for v in net if "outletType" in v}
            ):
                raise ValueError("load or vessel count")
            if name == "adan4041":
                if (
                    len(meta["reversed"]) != 968
                    or next(v["sn"] for v in net if "inlet" in v) != 779
                ):
                    raise ValueError("ADAN orientation")
                pulse(folder, tmp / "pulse")
                B, R, L, C, p, cor, ports = circuit(data / "ADAVN2023")
                if B.shape != (7552, 5515) or len(cor) != 18 or ports[0] != 778:
                    raise ValueError("AV mapping")
        bad = tmp / "wrong.zip"
        bad.write_bytes(b"broken input")
        try:
            cases.check(bad, cases.B6)
        except ValueError:
            return
        raise ValueError("bad input accepted")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("data", "archive", "configs"):
        cli.add_argument(k, type=Path)
    verify(**vars(cli.parse_args()))
