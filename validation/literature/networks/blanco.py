"""Blanco supplement replay with the later 4041-segment anatomy. Diagnostic only."""

import argparse
import json
import zipfile
from pathlib import Path

import fitz
import numpy as np
import yaml
from cases import MM, check, read
from periodic import admittance, tubes
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

# Supplement Fig. 3. First path of each curve followed by the lower and
# upper tick y (PDF points), and their values in mmHg or mL/s.
SITES = {
    "radial_R": (1, 2426, (2482, 123.99, 72.93, 70, 120), (2494, 122.25, 75.93, 0, 2)),
    "superior_mesenteric_C": (
        5,
        217,
        (285, 225.96, 166.40, 70, 130),
        (297, 223.98, 165.34, 0, 40),
    ),
    "inferior_mesenteric_C": (
        6,
        1963,
        (2031, 225.53, 166.37, 70, 130),
        (2043, 223.22, 167.97, 0, 10),
    ),
    "renal_R": (9, 502, (557, 417.86, 357.76, 70, 130), (569, 417.61, 358.53, 8, 20)),
    "common_hepatic_C": (
        11,
        640,
        (703, 512.95, 452.80, 70, 130),
        (715, 513.42, 450.70, 4, 18),
    ),
    "common_iliac_R": (
        13,
        780,
        (841, 609.91, 552.65, 70, 130),
        (853, 607.60, 554.71, -20, 60),
    ),
    "external_iliac_R": (
        14,
        1395,
        (1458, 609.28, 544.54, 70, 140),
        (1470, 609.84, 550.80, -20, 50),
    ),
    "popliteal_R": (
        16,
        2601,
        (2660, 703.99, 643.37, 70, 160),
        (2672, 703.67, 651.11, -5, 15),
    ),
}


def extract(archive, t):
    check(archive, "322a0d62397c7f0b08eb35b640dfd3f4da81101029f5b1d4c94a176a2dc818f8")
    with zipfile.ZipFile(archive) as z:
        doc = fitz.open(
            stream=z.read("/TBME-00573-2014.R2-suppmat.pdf"), filetype="pdf"
        )
    page = doc[2]
    path = page.get_drawings()[89]["items"]
    xy = np.array([tuple(it[1]) for it in path] + [tuple(path[-1][2])])
    x, y = xy.T
    if np.any(np.diff(x) < 0) or abs(np.ptp(x) - 158.46) > 0.1:
        raise ValueError("Fig. 1")
    pt = np.interp(
        t, (x - x[0]) / np.ptp(x), (652.69775 - y) * 12000 / (652.69775 - 527.69763)
    )
    pix = fitz.Pixmap(doc, page.get_images()[0][0])
    gray = np.frombuffer(pix.samples, np.uint8).reshape(700, 750, 3).mean(axis=2)
    # Fig. 2 baseline. Exclude ticks and the flat diastolic interval.
    y = np.full(578, 463.0)
    for i in range(140, 466):
        yy = np.flatnonzero(gray[45:590, i] < 180) + 45
        if not 1 <= len(yy) <= 36 or np.ptp(yy) > 16:
            raise ValueError((i, yy))
        y[i - 127] = np.median(yy)
    q = np.interp(t, np.arange(578) / 577, (463 - y) * 800 / 577)
    if abs(q.mean() - 112.116) > 3 or max(abs(np.diff(q))) > 15:
        raise ValueError(q.mean())
    paths = doc[4].get_drawings()
    refs = {}
    for name, (_, box, *axes) in SITES.items():
        r = paths[box]["rect"]
        refs[name] = []
        for start, lo, hi, m, M in axes:
            pts = [
                tuple(p)
                for d in paths[start : start + 4]
                for it in d["items"]
                if it[0] == "l" and 0 < it[2].x - it[1].x < 2
                for p in it[1:]
            ]
            x, y = np.array(sorted(pts)).T
            x = (x - r.x0) / r.width
            if abs(x[0]) > 0.005 or abs(x[-1] - 1) > 0.005 or max(np.diff(x)) > 0.02:
                raise ValueError((name, x[0], x[-1], max(np.diff(x))))
            refs[name].append(np.interp(t, x, m + (lo - y) * (M - m) / (lo - hi)))
    return q * 112.116e-6 / q.mean(), pt, refs, float(q.mean())


def replay(src, case, exe, archive, out, divisions, harmonics, legacy):
    if not (1 <= harmonics <= 100 and 1 <= divisions <= 64):
        raise ValueError("invalid resolution")
    spec, cfg = [
        yaml.load((case / (name + ".yaml")).read_text(), Loader=yaml.CSafeLoader)
        for name in ["case", "network"]
    ]
    vs = cfg["network"]
    a, b = np.array([[v["sn"], v["tn"]] for v in vs]).T - 1
    (root,) = [v["sn"] - 1 for v in vs if "inlet" in v]
    idx = np.array([v["node"] - 1 for v in spec["loads"]])
    loads = np.array([[v["Rp"], v["Rd"], v["C"]] for v in spec["loads"]])
    cor = np.isin(
        idx,
        [
            int(r["node"])
            for r in read(src / "ADAVN2023/arterial_BC.csv")
            if r["model"] == "S5_coronary"
        ],
    )
    if (len(vs), len(set(idx)), sum(cor)) != (4041, len(idx), 18) or any(
        v["Pout"] != 0 for v in spec["loads"]
    ):
        raise ValueError("requires the 4041-segment RCR projection")
    rows = tubes(cfg, src, True)
    if legacy:
        radius = rows[:, 1:3]
        group = np.where(radius > 0.0018, 0, np.where(radius >= 0.0007, 1, 2))
        we, wc, wm = np.array(
            [[0.9, 0.099, 0.001], [0.7, 0.25, 0.05], [0.45, 0, 0.55]]
        )[group].transpose(2, 0, 1)
        rows[:, 5:7] = 4e5 * we + 1e8 * wc * (
            1 / (1 + np.exp(7)) - 0.1 * np.log1p(np.exp(-7))
        )
        rows[:, 7:9] = 3e4 * wm
        # tubes() already applies Eq. 10 using the flag, even for unnamed perforators.
        if (
            np.count_nonzero(rows[:, 9] == 0.001) != 1294
            or not np.isin(rows[:, 9], [0.001, 0.004]).all()
        ):
            raise ValueError("perforator viscosity")
        loads[:, :2] = loads[:, :2].sum(axis=1)[:, None] * [0.2, 0.8]
    t = np.arange(1024) / 1024
    q, pt, refs, raw = extract(archive, t)
    qhat, phat = np.fft.rfft([q, pt]) / len(t)
    mats = admittance(exe, rows, loads, 1040.0, 1.0, harmonics, divisions)
    index = (np.r_[a, a, b, b, idx], np.r_[a, b, a, b, idx])
    n = max(a.max(), b.max()) + 1
    pressures, flows, terminal = [], [], []
    err = 0.0
    for j, mat in enumerate(mats):
        u, v, w = mat[: len(a)].T
        load = mat[len(a) :, 0]
        y = coo_matrix((np.r_[u, v, v, w, load], index), shape=(n, n)).tocsc()
        rhs = np.zeros(n, complex)
        rhs[root] = qhat[j]
        rhs[idx] += load * phat[j] * cor
        p = spsolve(y, rhs)
        qa, qb = u * p[a] + v * p[b], v * p[a] + w * p[b]
        ext = (p[idx] - phat[j] * cor) * load
        residual = np.zeros(n, complex)
        residual[root] = -qhat[j]
        for nodes, values in [(a, qa), (b, qb), (idx, ext)]:
            np.add.at(residual, nodes, values)
        err = max(err, float(max(abs(residual)) / qhat[0].real))
        pressures.append(p)
        flows.append(qa)
        terminal.append(ext)
    if (
        not np.isfinite(pressures).all()
        or err > 1e-7
        or abs(sum(terminal[0]) / qhat[0] - 1) > 1e-7
    ):
        raise ValueError("junction or DC check")

    def wave(h):
        return np.fft.irfft(h, n=len(t)) * len(t)

    p, f, o = map(np.array, (pressures, flows, terminal))
    rootp = wave(p[:, root]) / MM
    data = dict(
        time=t,
        inlet_ml_s=q * 1e6,
        PT_mmHg=pt / MM,
        root_mmHg=rootp,
        coronary_ml_s=wave(o[:, cor].sum(axis=1)) * 1e6,
    )
    report = dict(
        scope="cross-version linearized 4041, approximate sites",
        materials_and_split_2015=legacy,
        divisions=divisions,
        harmonics=harmonics,
        terminal_count=len(idx),
        raw_inlet_ml_s=raw,
        relative_residual=err,
        MAP=rootp.mean(),
        SBP=rootp.max(),
        DBP=rootp.min(),
        coronary_pct=100 * (o[0, cor].sum() / qhat[0]).real,
        sites={},
    )
    for name, (panel, *_) in SITES.items():
        ids = [
            j for j, r in enumerate(vs) if r["label"].rsplit("_", 1)[0] == "A_" + name
        ]
        # An anastomosis can reverse the last segment. Pick the widest origin.
        i = max((i for i in ids if a[i] not in b[ids]), key=lambda j: vs[j]["Rp"])
        result = dict(panel=panel, label=vs[i]["label"])
        for k, x, r in zip(
            ["P", "Q"], [wave(p[:, a[i]]) / MM, wave(f[:, i]) * 1e6], refs[name]
        ):
            data[name + "_" + k] = x
            data[name + "_" + k + "_ref"] = r
            result[k] = dict(
                model=x.mean(), reference=r.mean(), rmse=np.mean((x - r) ** 2) ** 0.5
            )
        report["sites"][name] = result
    out.mkdir()
    np.savetxt(
        out / "waves.csv",
        np.array(list(data.values())).T,
        header=",".join(data),
        delimiter=",",
        comments="",
    )
    np.savez_compressed(
        out / "spectra.npz", P_Pa=p, Q_m3_s=f, terminal_m3_s=o, terminal_node=idx + 1
    )
    (out / "comparison.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ["src", "case", "exe", "archive", "out"]:
        cli.add_argument(key, type=Path)
    cli.add_argument("--divisions", type=int, default=16)
    cli.add_argument("--harmonics", type=int, default=64)
    cli.add_argument("--legacy", action="store_true")
    replay(**vars(cli.parse_args()))
