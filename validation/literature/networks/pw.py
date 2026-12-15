"""PWDB pulse wave input and site diagnostics, Zenodo 3275625."""

import csv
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


# Charlton et al., export_pwdb.m lines 111-113. Fractions are relative
# to the segment length. Endpoint observations use the nearest cell center.
SITES = {
    "AorticRoot": (1, 0),
    "ThorAorta": (18, 1),
    "AbdAorta": (39, 0),
    "IliacBif": (41, 1),
    "Carotid": (15, 0.5),
    "SupTemporal": (87, 1),
    "SupMidCerebral": (72, 1),
    "Brachial": (21, 0.75),
    "Radial": (22, 1),
    "Digital": (112, 1),
    "CommonIliac": (44, 0.5),
    "Femoral": (46, 0.5),
    "AntTibial": (49, 1),
}


def observation_sites(vs):
    index = {v["label"]: v for v in vs}
    sites = []
    for name, (segment, fraction) in SITES.items():
        v = index[f"pw_{segment}"]
        # Move a roundoff margin inside the available cell-center interval.
        margin = 0.5 / v["M"] + 1e-12
        f = max(margin, min(fraction, 1 - margin))
        sites.append(
            dict(
                name="root" if segment == 1 else name,
                vessel=v["label"],
                location_m=v["L"] * f,
            )
        )
    return sites


def compare(path, i, data, onsets, sites):
    check(onsets, "1103ddc3852d6f2164b981582fad8d23", "md5")
    check(path, "81067f96d6078bbbb5cd9fce5d73f5bd", "md5")
    with onsets.open(encoding="utf-8-sig") as f:
        times = next(
            x
            for x in csv.DictReader(f, skipinitialspace=True)
            if int(x["Subject Number"]) == i
        )
    observed = {v["name"]: v for v in sites}
    period = data["phase_s"][-1]
    with zipfile.ZipFile(path) as z:
        result = {}
        for source, (segment, fraction) in SITES.items():
            key = "root" if segment == 1 else source
            location = observed[key]
            if location["vessel"] != f"pw_{segment}":
                raise ValueError("PWDB observation vessel " + source)
            delay = float(times[source + "_P"])
            if not 0 <= delay < period:
                raise ValueError("invalid published onset")
            item = dict(
                segment=segment,
                target_fraction=fraction,
                sample_m=location["location_m"],
                onset_s=delay,
            )
            ref_p = trace(z, source + "_P", i)
            ref_q = trace(z, source + "_U", i) * trace(z, source + "_A", i)
            # The author CSV cuts each site at its own pulse onset (500 Hz).
            # Only apply the author's offset. No fitted shift or peak matching.
            for field, ref, scale, unit in [
                ("P", ref_p, 1 / 133.33, "mmHg"),
                ("Q", ref_q * 1e6, 1e6, "mL_s"),
            ]:
                if any(float(times[source + "_" + k]) != delay for k in "UA"):
                    raise ValueError("PWDB field onset mismatch")
                phase = (np.arange(len(ref)) / 500 + delay) % period
                y = np.interp(phase, data["phase_s"], data[key + "_" + field] * scale)
                item[field] = dict(
                    samples=len(ref),
                    unit=unit,
                    rmse=float(np.mean((y - ref) ** 2) ** 0.5),
                    bias=float(np.mean(y - ref)),
                    sim_range=[float(y.min()), float(y.max())],
                    reference_range=[float(ref.min()), float(ref.max())],
                )
            result[source] = item
    return result
