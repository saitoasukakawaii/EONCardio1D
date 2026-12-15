"""PWDB all-subject steady resistance projection with native EONCardio0D."""

import argparse
import csv
import io
import json
import subprocess
import zipfile
from pathlib import Path

import numpy as np
from cases import MM, check


def run(src, configs, exe, out):
    check(
        src / "geo.zip",
        "113231b4d9cc001741ab55894a0966a9edfcaa188a106150948d6f8ddc18fb3a",
    )
    check(
        src / "pwdb_haemod_params.csv",
        "a7d9a94d3ef69497cb18f277374eb4fa95f30f2e137cbafe0ac3d03c3223695e",
    )
    check(configs, "8c3b4f2f86386b72250766aedea9db52", "md5")
    conf = np.loadtxt(configs, skiprows=1, delimiter=",")
    target = np.loadtxt(
        src / "pwdb_haemod_params.csv", skiprows=1, delimiter=",", usecols=[0, 11, 15]
    )
    if not (len(conf) == len(target) == 4374):
        raise ValueError("subject count")
    out.mkdir(exist_ok=False, parents=True)
    records = []
    with (
        zipfile.ZipFile(src / "geo.zip") as z,
        subprocess.Popen(
            [exe.resolve()], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
        ) as proc,
    ):
        for i, (par, ref) in enumerate(zip(conf, target), 1):
            v = np.loadtxt(
                io.BytesIO(z.read(f"geo/pwdb_geo_{i:04d}.csv")),
                delimiter=",",
                skiprows=1,
            )
            if (
                i != ref[0]
                or i != par[0]
                or v.shape != (116, 8)
                or not np.isfinite(v).all()
                or np.min(v[:, 3:6]) <= 0
                or not np.array_equal(v[:, 0], np.arange(1, 117))
            ):
                raise ValueError(f"geometry {i}")
            links = v[:, 1:3].astype(int) - 1
            idx = np.flatnonzero(v[:, 7] > 0)
            if not np.array_equal(idx, np.flatnonzero(v[:, 6] > 0)):
                raise ValueError(f"load pairing {i}")
            if i == 1:
                graph = links.copy()
                terms = idx.copy()
                n = graph.max() + 1
                edges = np.vstack(
                    (graph, np.column_stack([graph[terms, 1], np.full(len(terms), n)]))
                )
                print(n + 1, len(edges), 2, *edges.ravel(), 0, 1, n, 0, file=proc.stdin)
            if not np.array_equal(links, graph) or not np.array_equal(idx, terms):
                raise ValueError(f"topology changed {i}")
            length, r, s = v[:, 3:6].T
            # Integrate r^-4 exactly along a linear taper. Zero-frequency only.
            friction = 2 * np.pi * par[10] * par[11] / (par[11] - 1)
            resistance = (
                friction
                * length
                * (r * r + r * s + s * s)
                / (3 * np.pi**2 * (r * s) ** 3)
            )
            R = np.r_[resistance, v[terms, 7]] * 1e-6 / MM
            print(*R, file=proc.stdin, flush=True)
            state = np.fromstring(proc.stdout.readline(), sep=" ")
            if len(state) != n + 1 + len(edges) or not np.isfinite(state).all():
                raise RuntimeError(f"native solve failed at {i}")
            p = state[: n + 1]
            q = state[n + 1 :]
            balance = np.bincount(edges[:, 0], q, minlength=n + 1) - np.bincount(
                edges[:, 1], q, minlength=n + 1
            )
            if (
                q[0] <= 0
                or np.max(abs(balance[1:n])) > 1e-7
                or np.max(abs(p[edges[:, 0]] - p[edges[:, 1]] - R * q)) > 1e-7
            ):
                raise ValueError(f"Kirchhoff or pressure error at {i}")
            co = par[4] * par[5] / 60
            scale = co / q[0]
            aorta = par[14] + scale
            # Left brachial at 75% of segment 21 (export_pwdb.m).
            # The partial pressure drop is proportional to integral r(x)^-4 dx.
            a, b = links[20]
            u, v_end = r[20], s[20]
            w = u + 0.75 * (v_end - u)
            weight = (
                0.75
                * (u * u + u * w + w * w)
                / (u * u + u * v_end + v_end * v_end)
                * (v_end / w) ** 3
            )
            brachial = par[14] + scale * (p[a] + weight * (p[b] - p[a]))
            records.append(
                [
                    i,
                    co,
                    aorta,
                    ref[1],
                    aorta - ref[1],
                    brachial,
                    ref[2],
                    brachial - ref[2],
                    max(abs(balance[1:n])) * scale,
                ]
            )
        proc.stdin.close()
        if proc.wait():
            raise RuntimeError("native exit status")
    with (out / "subjects.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "id",
                "CO_ml_s",
                "root_mmHg",
                "root_ref",
                "root_delta",
                "brachial_mmHg",
                "brachial_ref",
                "brachial_delta",
                "max_balance_ml_s",
            ]
        )
        w.writerows(records)
    x = np.asarray(records)
    report = dict(
        subjects=len(x),
        segments_per_subject=116,
        loads=len(terms),
        scope="DC only, no wave propagation, not a full PWDB reproduction",
        root_mae_mmHg=np.abs(x[:, 4]).mean(),
        brachial_mae_mmHg=np.abs(x[:, 7]).mean(),
        max_balance_ml_s=x[:, -1].max(),
    )
    (out / "summary.json").write_text(
        json.dumps(report, allow_nan=False, indent=2) + "\n"
    )
    print(report)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ("src", "configs", "exe", "out"):
        cli.add_argument(k, type=Path)
    run(**vars(cli.parse_args()))
