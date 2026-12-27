"""Read the public TBADFlow catheter data and Fig. 5a MRI flow traces locally.

The upstream data stay outside the repository. See tbadflow.md for versions,
license, signal definitions and the limitations of figure digitization.
"""
from hashlib import sha256
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np

DOI = "https://doi.org/10.1038/s41598-023-49942-0"
DATA = "https://doi.org/10.25740/tz375fg1985"
PRESSURE_SHA = "4f69989adf5cef224df73de1803edf9ba0102daab0cba7347648d8f4df359f14"
PAPER_SHA = "1e565d0df87d316d18b39b194319792595c7420456ab6ad051619a210afa10bd"
MESH_SHA = "c91b44824180a2200d4e032f5025f983b4c32cd4a470e506537045619b360238"
LABELS = {"OR": "tbadNat", "EN": "tbadEnt", "EX": "tbadExt"}
SITES = ["inlet", "outlet"]+[f"{side}{j}" for side in "TF" for j in range(1, 6)]
# Table 1 (systolic, diastolic, mean inlet pressures), Fig. 7 peak signed
# interluminal difference, and reported 4D-flow FL fraction (percentage).
PUBLISHED = {"OR": (126.4, 60.0, 86.1, 7.9, 73.7),
             "EN": (137.7, 69.9, 96.2, 14.6, 55.2),
             "EX": (142.1, 73.5, 98.9, -13.2, 56.4)}


def verified(path, digest):
    raw = Path(path).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Unexpected SHA-256 for {path}. Check the version against tbadflow.md.")
    return raw


def read_pressure(path, *, keep_beats=False):
    """Return each channel in mmHg, five separate beats or their phase mean."""
    archive = verified(path, PRESSURE_SHA)
    result = {}
    with ZipFile(io.BytesIO(archive)) as source:
        files = [name for name in source.namelist() if name.endswith(".txt")]
        if len(set(files)) != 36 or len(files) != 36:
            raise ValueError("invalid TBADFlow pressure archive")
        for label, folder in LABELS.items():
            result[label] = {}
            for site in SITES:
                member = f"cathPressure/{folder}/{folder}_{site}.txt"
                data = np.loadtxt(io.BytesIO(source.read(member)))
                if (data.shape != (2000, 2) or not np.isfinite(data).all()
                        or not np.allclose(data[:, 0], np.arange(2000)/400., rtol=0., atol=1.e-12)):
                    raise ValueError(f"invalid samples or time grid in {member}")
                beats = data[:, 1].reshape(5, 400)
                result[label][site] = beats if keep_beats else beats.mean(axis=0)
    return result


def _curves(ops):
    """Digitize only the two measured series in Fig. 5a of the pinned PDF.

    Each stroke contains the seven traces on its side of the panel. The y axis
    spans -30..200 mL/s. Use the actual panel frame and zero line, which differ
    slightly for 2D-PC (black dashed) and 4D flow (green). The PDF simplifies
    one polyline, so recover its single missing intermediate point by linear
    interpolation. No alignment with the catheter data or solver is performed.
    """
    result = {}
    paths = []
    rgb, shift = (), (0., 0.)
    colors = {(0.451, 0.816, 0.333): 20, (0.137, 0.122, 0.125): 40}
    for i, (args, op) in enumerate(ops):
        if op == b"cm":
            shift = tuple(map(float, args[4:]))
        elif op == b"RG":
            rgb = tuple(map(float, args))
        elif op == b"m":
            paths.append([args])
        elif op == b"l" and paths:
            paths[-1].append(args)
        elif op in (b"c", b"f", b"n", b"B", b"b", b"s"):
            paths = []
        elif op == b"S":
            series, paths = paths, []
            if len(series) != 7 or min(map(len, series)) < 19 or shift[1] < 520 or rgb not in colors:
                continue
            dx, origin = shift
            n = colors[rgb]
            label = "OR" if origin > 650 else "EN" if origin > 580 else "EX"
            key = label, "T" if dx < 200 else "F", n
            # The next translated horizontal stroke is the zero axis.
            k = next(j for j in range(i+1, i+12) if ops[j][1] == b"cm")
            zero = float(ops[k][0][5])
            width = float(ops[k+2][0][0])
            h = next(float(ops[j+3][0][1]) for j in range(i-3, i-900, -1)
                     if ops[j][1] == b"cm" and ops[j+2][1] == b"l"
                     and abs(float(ops[j+2][0][0])-width) < .01
                     and ops[j+3][1] == b"m" and 50 < float(ops[j+3][0][1]) < 55)
            if key in result or not 214 < width < 216:
                raise ValueError("invalid figure layout")
            q = []
            for station, path in enumerate(series):
                x, y = np.asarray(path, dtype=float).T
                ticks = (x*7/width-station)*n
                ts = np.rint(ticks)
                if (np.max(abs(ts-ticks)) > .025 or ts[0] != 0 or ts[-1] != n-1
                        or not np.all(np.diff(ts) > 0) or len(ts) < n-1):
                    raise ValueError(f"invalid Fig. 5 time axis at {key}, station {station}")
                q.append(np.interp(np.arange(n), ts, (y+origin-zero)*230/h))
            result[key] = np.array(q)
    if len(result) != 12:
        raise ValueError("incomplete Fig. 5 data")
    return result


def read_flow(paper):
    """Return q[label, side, frames][plane, frame] in mL/s incl. the two DAo planes."""
    from pypdf import PdfReader

    pdf = PdfReader(io.BytesIO(verified(paper, PAPER_SHA)))
    return _curves(pdf.pages[8].get_contents().operations)


def pressures(p):
    return np.array([[p[f"{side}{j}"] for j in range(1, 6)] for side in "TF"])


def signed_peak(delta):
    i, j = np.unravel_index(np.abs(delta).argmax(), delta.shape)
    return dict(mmHg=float(delta[i, j]), site=int(i+1), phase=float(j/delta.shape[1]))


def range_and_sign(delta):
    return {"min_mmHg": float(delta.min()), "max_mmHg": float(delta.max()),
            "positive_sample_fraction": float(np.mean(delta > 0.))}


def share(q):
    """Percent of net volume in FL, aggregated over matched interior sites."""
    if q.ndim != 3 or q.shape[0] != 2 or not np.isfinite(q).all():
        raise ValueError("expected finite paired flows by site and phase")
    total = q.sum()
    if abs(total) <= np.finfo(float).eps*np.abs(q).sum():
        raise ValueError("undefined net volume fraction")
    return float(100.*q[1].sum()/total)


def net_consistency(t, f):
    """Lower bound for a periodic two-channel model with no interior shunts.

    Each interior plane has the same cycle-mean flow in a given lumen.
    There is one exact constraint on the two unknown means, namely their
    sum equals the measured proximal descending flow. Project only to
    measure the inconsistency. Never replace either signal for simulation.
    """
    means = np.array([t[1:6].mean(axis=1), f[1:6].mean(axis=1)])
    pair = means.mean(axis=1)
    projected = pair+.5*(t[0].mean()-pair.sum())
    residual = means-projected[:, None]
    return dict(interior_total_ml_s=means.sum(axis=0).tolist(),
                minimum_rmse_ml_s=float(np.sqrt(np.mean(residual**2))))


def audit(p, q):
    summary = {}
    for label, values in PUBLISHED.items():
        inlet = p[label]["inlet"]
        tl, fl = pressures(p[label])
        if inlet.shape != (400,) or tl.shape != (5, 400) or fl.shape != (5, 400):
            raise ValueError("unexpected phase-averaged pressure shape")
        peak = signed_peak(tl-fl)
        stats = [float(inlet.max()), float(inlet.min()), float(inlet.mean())]
        splits, net, consistency = {}, {}, {}
        for n in (20, 40):
            t, f = (q[label, side, n] for side in "TF")
            if (t.shape != (7, n) or f.shape != t.shape or not np.isfinite([t, f]).all()
                    or not np.allclose(t[[0, -1]], f[[0, -1]], rtol=0., atol=.02)):
                raise ValueError("inconsistent measurement planes")
            consistency[n] = net_consistency(t, f)
            splits[n] = share(np.array([t[1:6], f[1:6]]))
            net[n] = [float(x) for x in t[[0, -1]].mean(axis=1)]
        # Printed pressures and fractions have one decimal. Include a small
        # digitization allowance for the MRI volume ratio only.
        if (not np.allclose(stats+[peak["mmHg"]], values[:4], rtol=0., atol=.05001)
                or abs(splits[20]-values[4]) > .08):
            raise ValueError(f"published measurements not reproduced for {label}")
        summary[label] = dict(inlet_sys_dia_mean_mmHg=stats, peak_delta=peak,
                              delta=range_and_sign(tl-fl), fl_net_percent=splits, dao_prox_dist_ml=net,
                              net_consistency=consistency)
    return summary
