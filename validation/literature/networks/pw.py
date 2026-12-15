"""PWDB pulse wave input and site diagnostics, Zenodo 3275625."""

import zipfile

import numpy as np
from cases import MM, check


def trace(z, name, i):
    with z.open("csv/PWs_" + name + ".csv") as f:
        for _ in range(i):
            next(f)
        line = np.fromstring(next(f).decode(), sep=",")
        if line[0] != i:
            raise ValueError("PWDB wave index")
        vals = line[1:]
        n = np.isfinite(vals).sum()
        if n < 2 or not np.isfinite(vals[:n]).all() or not np.isnan(vals[n:]).all():
            raise ValueError("PWDB padding")
        return vals[:n]


def inlet(path, i, period):
    check(path, "81067f96d6078bbbb5cd9fce5d73f5bd", "md5")
    with zipfile.ZipFile(path) as z:
        q = trace(z, "AorticRoot_U", i) * trace(z, "AorticRoot_A", i)
    return np.column_stack((np.linspace(0, period, len(q) + 1), np.r_[q, q[0]]))


def compare(path, i, data):
    with zipfile.ZipFile(path) as z:
        result = {}
        for key, source in [("root", "AorticRoot_P"), ("pw_7", "Brachial_P")]:
            ref = trace(z, source, i)
            t = data["phase_s"] / data["phase_s"][-1]
            p = np.interp(np.arange(len(ref)) / len(ref), t, data[key + "_P"] / MM)
            result[key] = dict(
                midpoint_range_mmHg=[float(p.min()), float(p.max())],
                ref_range_mmHg=[float(ref.min()), float(ref.max())],
                rmse_mmHg=float(np.sqrt(np.mean((p - ref) ** 2))),
            )
        return result
