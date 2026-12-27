"""Reconstruct finite-volume budgets from full-rate diagnostic integrals."""
import csv
import math
from collections import defaultdict

import numpy as np

from fossan_fields import junctions, trapezoid
from fossan_source import MMHG, MU, RHO, require

KEYS = ("cycle", "vessel", "steps", "T", "Pmin_in", "Pmax_in", "Pmean_in", "Qmean_in",
        "Pmin_out", "Pmax_out", "Pmean_out", "Qmean_out", "V_start", "V_end", "volume_residual",
        "Pc_start", "Pc_end")


def read_diagnostics(path, network, settings):
    with path.open() as stream:
        rows = csv.DictReader(stream)
        require(tuple(rows.fieldnames) == KEYS, "unknown diagnostic columns")
        parsed = []
        for j, raw in enumerate(rows):
            cycle, idx = divmod(j, len(network))
            out = "outletType" in network[idx]
            expected = KEYS if out else KEYS[:-2]
            require(None not in raw and all(raw[k] is not None for k in KEYS)
                    and tuple(k for k in raw if raw[k]) == expected, "unexpected diagnostic fields")
            item = {k: float(raw[k]) for k in expected}
            require(all(math.isfinite(x) for x in item.values()) and item["cycle"] == cycle+1
                    and item["vessel"] == idx and abs(item["T"]-settings["Period"]) < 2e-11
                    and item["steps"] == round(settings["Period"]/settings["dt"])
                    and min(item["V_start"], item["V_end"]) > 0, "invalid vessel diagnostics")
            for side in ("in", "out"):
                require(item["Pmin_"+side] <= item["Pmean_"+side] <= item["Pmax_"+side],
                        "pressure outside cycle range")
            parsed.append(item)
    require(len(parsed) == len(network)*settings["cycles"], "wrong number of cycles")
    return [parsed[j:j+len(network)] for j in range(0, len(parsed), len(network))]


def budgets(path, cfg, inlet, waves):
    net, settings = cfg["network"], cfg["solver"]
    rows = read_diagnostics(path/"results/cycle_diagnostics.csv", net, settings)
    period = settings["Period"]
    sv = float(trapezoid(inlet[:, 1], inlet[:, 0]))
    max_vessel = max_network = max_load = max_node = max_inlet = max_skip = 0.
    samples = round(period/settings["dt"])//settings["OUTPUTNSTEP"]
    for n, values in enumerate(rows):
        net_dv = 0.
        nodal = defaultdict(float)
        for i, (v, item) in enumerate(zip(net, values)):
            prev = rows[n-1][i] if n else None
            dv = item["V_end"]-item["V_start"]
            net_dv += dv
            qi = item["Qmean_in"]
            qo = item["Qmean_out"]
            residual = dv-item["T"]*(qi-qo)
            require(abs(residual-item["volume_residual"]) < 2e-18, "inconsistent volume residual")
            max_vessel = max(max_vessel, abs(residual))
            if prev:
                require(item["V_start"] == prev["V_end"], "discontinuous FV inventory")
            if "inlet" in v:
                max_inlet = max(max_inlet, abs(item["T"]*qi-sv))
                net_dv -= item["T"]*qi
            else:
                nodal[v["sn"]] -= qi
            if "outletType" in v:
                net_dv += item["T"]*qo
                require(abs(item["Pc_start"]-(prev["Pc_end"] if prev else v["Pinit"])) < 1e-8,
                        "inconsistent capacitor state")
                delta = item["Pc_end"]-item["Pc_start"]
                # Sum C dPc/dt = Q - (Pc-Pout)/R2, with P = Pc+R1 Q.
                mean_p = v["Pout"]+(v["R1"]+v["R2"])*qo-v["R2"]*v["Cc"]*delta/item["T"]
                max_load = max(max_load, abs(mean_p-item["Pmean_out"]))
            else:
                nodal[v["tn"]] += qo
            if n >= len(rows)-2:
                start = (n-len(rows)+2)*samples
                for side in ("in", "out"):
                    recorded = waves[v["label"]].at("p", side)[start:start+samples]
                    skipped = (min(recorded)-item["Pmin_"+side], item["Pmax_"+side]-max(recorded))
                    require(min(skipped) > -1e-7, "saved extrema disagree with full-rate diagnostics")
                    max_skip = max(max_skip, *skipped)
        max_network = max(max_network, abs(net_dv))
        max_node = max(max_node, max(map(abs, nodal.values()), default=0.))
    require(max_vessel < 1e-15 and max_network < 1e-13 and max_node < 1e-13
            and max_inlet < 1e-15 and max_load < 1e-6, "inventory, inlet or outflow audit failed")
    return dict(steps=sum(int(c[0]["steps"]) for c in rows), cycles=len(rows),
                cells=sum(v["M"] for v in net), vessels=len(net), outlets=sum("R1" in v for v in net),
                stroke_ml=sv*1e6, vessel_m3=max_vessel, network_m3=max_network, inlet_m3=max_inlet,
                mean_junction_m3_s=max_node, capacitor_pa=max_load, missed_extremum_pa=float(max_skip),
                inlet_mmhg=rows[-1][0]["Pmean_in"]/MMHG)


def face_audit(cfg, waves):
    pairs = {v["label"]: (v["sn"], v["tn"]) for v in cfg["network"]}
    lesions = [v for v in cfg["network"] if v.get("stenosis")]
    require(len(lesions) <= 1, "expected at most one lesion")
    result = junctions(pairs, waves, lesions[0]["tn"] if lesions else None)
    require(result["junction_m3_s"] < 1e-13 and result["junction_pa"] < 1e-5,
            "junction mass or head mismatch")
    return result


def stenosis(cfg, waves):
    """Equation 2.4 checked against the two actual finite-volume faces."""
    lesion = next(v for v in cfg["network"] if v.get("stenosis"))
    up, down = waves["v18"], waves["v18d"]
    q = up.q[:, -1]
    head = up.head(-1)-down.head(0)
    r = lesion["Rd"]
    a0 = math.pi*r*r
    area = .25*a0
    require(lesion["stenosis rate"] == .75 and lesion["Ls"] == .01, "wrong lesion")
    viscous = 8.*math.pi*MU*(.83*.01+1.64*r)/area**2
    expansion = 1.52*RHO*(a0/area-1.)**2/(2.*a0**2)
    loss = q*(viscous+expansion*abs(q))
    n = len(q)//2
    period = cfg["solver"]["Period"]
    gap = float(np.max(abs(head-loss)))
    if not lesion["stenosis_inertia"]:
        require(gap < 1e-5, "resistive lesion disagrees with Eq. 2.4")
    # The inertial control's previous micro-step Q is not in the decimated
    # fields. Its gap to Eq. 2.4 is a contrast, not a residual tolerance.
    return dict(linear=viscous, quadratic=expansion, inertia=lesion["stenosis_inertia"],
                q_min_ml_s=float(q[n:].min()*1e6), q_max_ml_s=float(q[n:].max()*1e6),
                mean_mmhg=float(head[n:].mean()/MMHG), peak_mmhg=float(head[n:].max()/MMHG),
                eq24_gap_pa=gap, sampled_loss_j=float(period*np.mean(q[n:]*loss[n:])))
