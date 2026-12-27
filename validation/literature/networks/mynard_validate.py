"""Offline audit of the time-domain solver. Reads its CSV results only.
Every beat starts exactly on a clock tick, including t=0 of the last cycle.
"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from mynard_settings import settings


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def array(path):
    with path.open() as f:
        names = next(csv.reader(f))
        data = np.loadtxt(f, delimiter=",", ndmin=2)
    if (
        len(set(names)) != len(names)
        or data.shape[1] != len(names)
        or not np.isfinite(data).all()
    ):
        raise ValueError("invalid CSV " + str(path))
    return dict(zip(names, data.T))


def save(path, fields, records):
    with path.open("x") as f:
        w = csv.writer(f)
        w.writerow(fields.split())
        w.writerows(records)


def rms(y):
    return np.sqrt(np.mean(y * y))


def audit_raw(folder):
    """Check topology and conservation without any author waveform or score."""
    s = array(folder / "signals.csv")
    cycles = rows(folder / "cycles.csv")
    nc = len(cycles)
    controls = settings(folder, nc, allow_historical=True)
    if (
        len(s) != 810
        or nc < 2
        or s["t"].shape != (1600,)
        or not np.allclose(
            s["t"], nc * 0.8 + np.arange(-1599, 1) * 0.001, atol=1.0e-10, rtol=0
        )
    ):
        raise ValueError("time or site count")
    e = array(folder / "transfers.csv")
    v = array(folder / "storage.csv")
    ledger = rows(folder / "ledger.csv")
    if len(ledger) != 396 or len({r["key"] for r in ledger}) != 396:
        raise ValueError("ledger")
    n = len(v["id"])
    m = len(e["id"])
    if not np.array_equal(e["id"], np.arange(m)) or not np.array_equal(
        v["id"], np.arange(n)
    ):
        raise ValueError("indices")
    if (n < 948 or m != n+166 or np.any(e["kind"] < 0) or np.any(e["kind"] > 4)
            or any(not np.array_equal(e[k], np.floor(e[k])) for k in ("a", "b", "kind"))):
        raise ValueError("edge type or index")
    a, b = e["a"].astype(int), e["b"].astype(int)
    if np.any((a < 0) | (b < 0) | (a >= n) | (b >= n) | (a == b)) or not np.array_equal(
        np.bincount(e["kind"].astype(int)), [n - 552 + 396, 198, 48, 72, 4]
    ):
        raise ValueError("edges")
    flux = e["integral_ml"]
    balance = (
        v["initial_ml"]
        - v["final_ml"]
        + np.bincount(b, weights=flux, minlength=n)
        - np.bincount(a, weights=flux, minlength=n)
    )
    vessel = []
    used = np.zeros(m, dtype=bool)
    covered = set()
    for r in ledger:
        i, j = int(r["first"]), int(r["last"])
        if not (0 <= i < j < m and (j-i) % 2 == 1) or np.any(used[i:j+1]):
            raise ValueError("ledger range or overlap")
        used[i:j+1] = True
        if not np.array_equal(b[i:j], a[i + 1 : j + 1]) or np.any(
            e["kind"][i : j + 1] != 0
        ):
            raise ValueError("discontinuous segment")
        ids = b[i:j]
        if np.min(ids) < 4 or len(set(ids)) != len(ids) or covered.intersection(ids):
            raise ValueError("ledger cell overlap")
        covered.update(ids)
        if (not all(np.isfinite(float(r[k])) for k in ("peak_mid", "peak_segment", "prev_mid", "prev_segment"))
                or np.any(v["initial_ml"][ids] <= 0.) or np.any(v["final_ml"][ids] <= 0.)):
            raise ValueError("invalid segment state")
        start = v["initial_ml"][ids].sum()
        end = v["final_ml"][ids].sum()
        if not np.allclose(
            [start, end, flux[i], flux[j]],
            [
                float(r[k])
                for k in [
                    "V_start_ml",
                    "V_end_ml",
                    "Qin_integral_ml",
                    "Qout_integral_ml",
                ]
            ],
            rtol=1e-11,
            atol=1e-11,
        ):
            raise ValueError("ledger mismatch")
        y = s["P_" + r["key"]]
        if max(y[-800:]) > float(r["peak_mid"]) + 1.0e-8:
            raise ValueError("peak mismatch")
        vessel.append(
            [
                r["key"],
                flux[i],
                flux[j],
                end - start,
                flux[i] - flux[j] - (end - start),
                rms(y[800:] - y[:800]),
            ]
        )
    if not np.array_equal(used, e["kind"] == 0) or len(covered) != n-552:
        raise ValueError("ledger coverage")
    err = max(abs(r[4]) for r in vessel)
    if err > 1e-8 or abs(balance).max() > 1e-8:
        raise ValueError("mass balance")
    conv = rows(folder / "convergence.csv")
    if len(conv) != nc or any([int(r["beat"]) for r in records] != list(range(1, nc+1))
                              for records in (cycles, conv)):
        raise ValueError("missing cycles")
    for records, labels in ((cycles, {"worst"}), (conv, {"mid_worst", "segment_worst"})):
        if any(not np.isfinite(float(x)) for r in records for k, x in r.items() if k not in labels):
            raise ValueError("nonfinite cycle metrics")
    for key, prev, stat in [
        ("peak_mid", "prev_mid", "mid_max_pct"),
        ("peak_segment", "prev_segment", "segment_max_pct"),
    ]:
        change = max(abs(float(r[key])-float(r[prev]))/max(abs(float(r[prev])), 1.e-9)
                     for r in ledger) * 100
        if abs(change - float(conv[-1][stat])) > 1.0e-8:
            raise ValueError("convergence mismatch")

    def first(key):
        good = np.array([0 <= float(r[key]) < 1 for r in conv])
        if good[0]:
            raise ValueError("first beat cannot demonstrate convergence")
        return int(np.where(~good)[0].max() + 2) if good[-1] else None

    if any(np.min(s[k]) < 0 or np.max(s[k]) > 1 for k in ["Ztv", "Zmv", "Zav", "Zpv"]):
        raise ValueError("leaflet bounds")
    if any(np.min(s[k]) <= 0 for k in ["Vlv", "Vrv", "Vra", "Vla"]):
        raise ValueError("volume")
    summary = {
        "paper_qualified": False,
        "settings": controls,
        "beats": nc,
        "cells": n-552,
        "junction_and_storage_error_ml": max(abs(balance)),
        "segment_error_ml": err,
        "mid_stable_from": first("mid_max_pct"),
        "segment_stable_from": first("segment_max_pct"),
        "peak_mid_change_pct": float(conv[-1]["mid_max_pct"]),
        "peak_segment_change_pct": float(conv[-1]["segment_max_pct"]),
    }
    return summary, vessel, s, cycles


def audit(folder, fig, out):
    summary, vessel, s, cycles = audit_raw(folder)
    ref = array(fig)
    if (len(ref) != 25 or ref["t_s"].shape != (800,) or
            not np.allclose(ref["t_s"], np.arange(800) * .001, atol=1.e-12, rtol=0)):
        raise ValueError("Figure 4 clock or site count")
    final = {k: v[-801:-1] for k, v in s.items()}
    out.mkdir()
    save(
        out / "segments.csv",
        "key inlet_ml outlet_ml volume_change_ml error_ml pressure_beat_rms_mmHg",
        vessel,
    )
    table = []
    traces = [ref["t_s"]]
    fields = ["t_s"]
    for k, r in ref.items():
        if k == "t_s":
            continue
        y = final[{"P_LeftAtrium": "LA", "P_RightAtrium": "RA"}.get(k, k)]
        z = y - r
        corr = np.corrcoef(y, r)[0, 1]
        if not np.isfinite(corr):
            raise ValueError(k)
        table.append(
            [k, r.mean(), y.mean(), np.ptp(r), np.ptp(y), rms(z), np.std(z), corr]
        )
        fields.extend([k, k + "_fig4"])
        traces.extend([y, r])
    save(
        out / "figure4.csv",
        "key reference simulated ref_span sim_span rmse centered_rmse r",
        table,
    )
    save(out / "traces.csv", " ".join(fields), np.stack(traces, 1))
    ao = final["P_AoRt"]
    pa = final["P_MPA"]
    la = final["LA"]
    ra = final["RA"]
    av = float(cycles[-1]["SVav"]) / 0.8
    pv = float(cycles[-1]["SVpv"]) / 0.8

    def ratio(key):
        # Flow peak proxy, before and after atrial onset.
        u = final[key]
        return max(u[350:650]) / max(u[650:])

    def ef(key):
        y = final[key]
        return np.ptp(y) / max(y)

    line = [
        ("HR", "bpm", 75, 75),
        ("CO", "L/min", 6.2, av * 0.06),
        ("SVR", "mmHg.s/mL", 0.90, (ao.mean() - ra.mean()) / av),
        ("PVR", "mmHg.s/mL", 0.06, (pa.mean() - la.mean()) / pv),
    ]
    for key, goal in zip(["Vlv", "Vrv", "Vla", "Vra"], [141, 156, 115, 110]):
        line.append((key + "_max", "mL", goal, max(final[key])))
    line.extend(
        [
            ("LV_EF", "ratio", 0.60, ef("Vlv")),
            ("RV_EF", "ratio", 0.53, ef("Vrv")),
            ("Vla_min", "mL", 75, min(final["Vla"])),
            ("Vra_min", "mL", 58, min(final["Vra"])),
            ("LA", "mmHg", 8, la.mean()),
            ("RA", "mmHg", 4, ra.mean()),
            ("AoRt", "mmHg", 97, ao.mean()),
            ("AoRt_PP", "mmHg", 38, np.ptp(ao)),
            ("PT", "mmHg", 15, pa.mean()),
            ("PT_PP", "mmHg", 10, np.ptp(pa)),
            ("Portal_II", "mmHg", 8, final["P_vHepPort(II)"].mean()),
            ("MV_EA_flow", "ratio", 2.1, ratio("Qmv")),
            ("TV_EA_flow", "ratio", 1.8, ratio("Qtv")),
        ]
    )
    for k, hi, lo in [("LV", 1527, -2200), ("RV", 257, -232)]:
        z = np.gradient(s[k], 0.001)[-801:-1]
        line.extend(
            [
                (k + "_dpdt_max", "mmHg/s", hi, max(z)),
                (k + "_dpdt_min", "mmHg/s", lo, min(z)),
            ]
        )
    save(
        out / "table6.csv",
        "key unit paper simulated relative_error_pct",
        [[k, u, r, y, 100 * (y - r) / abs(r)] for k, u, r, y in line],
    )
    summary.update({
        "final_net_sv_ml": av * 0.8,
        "outflow_difference_ml": (av - pv) * 0.8,
        "Fig4_correlations_ge_0.9": int(sum(r[-1] >= 0.9 for r in table)),
        "CO_L_min": av * 0.06,
        "AoRt_rmse_mmHg": rms(ao - ref["P_AoRt"]),
        "LAD_r": float(next(r[-1] for r in table if r[0] == "Q_LAD(III)")),
    })
    (out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False))
    print(summary)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for key in ("folder", "fig", "out"):
        p.add_argument(key, type=Path)
    audit(**vars(p.parse_args()))
