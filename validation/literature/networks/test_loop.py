"""Offline integration and guard checks with supplied PMR data and native driver."""

import argparse
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from pmr_loop import prepare
from pmr_rebuild import assemble
from pmr_score import read_run


def check_case(src, exe):
    names, y0, rhs, forcing, pattern, atol = assemble(src)
    assert len(names) == len(y0) == 319 and pattern.shape == (319, 319)
    assert y0[1] == 0.0007072 and np.all(atol > 0)
    f = forcing(0.0, y0)
    assert abs(f[3] - 1.1868185291586883e-3) < 1e-14
    dy = np.zeros_like(y0)
    rhs(0.0, y0, dy)
    assert np.isfinite(dy).all() and abs(dy[3] + f[3]) < 1e-14
    with TemporaryDirectory() as temp:
        d = Path(temp)
        for mode in ["source", "serial", "source-equilibrated", "serial-equilibrated"]:
            prepare(src, d / mode, mode, 2, 0.01)

        def cfg(m):
            return json.loads((d / m).read_text())

        assert cfg("source")["core"] == cfg("serial")["core"]
        assert cfg("source-equilibrated")["core"] == cfg("serial-equilibrated")["core"]

        def storage(doc):
            h = doc["core"]
            return sum(z[0] for z in h["chambers"]) + sum(
                z[0] * z[1] for z in h["vessels"]
            )

        assert abs(storage(cfg("source")) - storage(cfg("serial-equilibrated"))) < 1e-17
        prepare(src, d / "hybrid", "source", 2, 0.01, c0=True)
        hy = cfg("hybrid")
        assert len(hy["network"]) == 102 and hy["network"][0]["sn"] == 1
        assert {r[0] for r in hy["loads"]} == {
            v["tn"] for v in hy["network"] if "outletType" in v
        }

        def reject(doc, expected):
            file = d / "bad.json"
            file.write_text(json.dumps(doc))
            x = subprocess.run(
                [exe.resolve(), file, d / "unexpected.csv"],
                capture_output=True,
                text=True,
                timeout=10,
                check=False,
            )
            assert (
                x.returncode
                and expected in x.stderr
                and not (d / "unexpected.csv").exists()
            )

        bad = cfg("source")
        bad["mode"] = "unknown"
        reject(bad, "experiment controls")
        bad = cfg("source")
        bad["loads"][0] = bad["loads"][1]
        reject(bad, "bed")
        bad = cfg("source")
        bad["loads"][0][2] = -1.0
        reject(bad, "invalid R/RCR")
        (d / "config.json").write_text(json.dumps(cfg("source")))
        (d / "history.csv").write_text("t_s,active_error_m3\n0,0\n0.001,0\n")
        try:
            read_run(d)
        except ValueError as err:
            assert "incomplete" in str(err)
        else:
            raise AssertionError("accepted truncated history")
    print(
        "snapshot, forcing, routing, storage, C0, bad modes, loads and incomplete history checked"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ["src", "exe"]:
        p.add_argument(k, type=Path)
    check_case(**vars(p.parse_args()))
