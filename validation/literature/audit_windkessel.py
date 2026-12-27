"""Independent checks of the native WK3 calibration and longer forward runs.

All comparisons use SI internally. The independent cold executable writes
step extrema at vessel faces, even if cell output is disabled. No extrapolation
of these errors to a clinical population is implied.
"""
import argparse
import csv
import json
import math
from pathlib import Path

from windkessel_sweep import CASES, STRATEGIES, applies, case_setup, sha, source_ids
from xiao_network import BRANCHES

HERE = Path(__file__).resolve().parent
REPORT = HERE/"windkessel-results"
TUBE = {"cca": (2.4875e8, 1.8697e9, 1.7529e-10), "uta": (1.1752e7, 1.1167e8, 1.0163e-8)}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def near(a, b, reason, rel=2.e-10, absolute=1.e-15):
    if not math.isfinite(a) or not math.isfinite(b) or not math.isclose(a, b, rel_tol=rel, abs_tol=absolute):
        raise ValueError(f"{reason}: {a} versus {b}")


def read(path, header=False):
    with path.open() as f:
        if header:
            next(f)
        return list(csv.DictReader(f, delimiter="\t" if path.suffix == ".log" else ","))


def numbers(row, strings=()):
    result = {key: val if key in strings else float(val) for key, val in row.items()}
    require(all(math.isfinite(v) for k, v in result.items() if k not in strings),
            f"nonfinite row {row}")
    return result


def write_table(path, data):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def replay_stats(row, target, period):
    r = numbers(row, ("method", "stage"))
    change = r["Pc_end"]-r["Pc_start"]
    near(r["T"], period, "period")
    near(r["tau"], r["R2"]*r["Cc"], "RC product")
    gamma = r["retained"]
    require(abs(gamma) < 1. and r["steps"] > 0 and int(r["steps"]) == r["steps"], "invalid map")
    if r["method"] == "exponential_mean":
        near(gamma, math.exp(-period/r["tau"]), "analytic retention")
    else:
        require(r["method"] == "explicit_euler" and 0. < gamma < math.exp(-period/r["tau"]),
                "explicit decay expected on these meshes")
    near(r["replay_error"], 0., "replayed capacitor", absolute=1.e-7)
    pc = r["Pc_start"]+change/(1.-gamma)
    near(pc, r["Pc_periodic"], "affine fixed point", absolute=5.e-7)
    predicted = r["Pout"]+(r["R1"]+r["R2"])*r["Qmean"]
    near(r["Pmean_periodic"], predicted, "DC impedance")
    correction = change*r["tau"]/period
    near(r["Pmean"], predicted-correction, "transient pressure correction")
    residual = max(abs(pc-r["Pc_end"]), abs(correction), abs(change))/target
    near(r["residual"], residual, "load periodicity", absolute=1.e-10)
    return r


def check_export(config, exported):
    """Reconstruct the only changes allowed in a standalone cold case."""
    opt = config["tuneWindKessel"]
    solver = config["solver"]
    length = exported["solver"]["cycles"]
    saved = solver["cycles"]-solver.get("outputCycles", solver["cycles"]-1)
    cold_min = max(solver["cycles"], opt.get("minCycles", 2), opt.get("coldMinCycles", 0))
    require(type(length) is int and cold_min <= length <= opt.get("maxCycles", 40), "cold duration")
    network = []
    require(len(config["network"]) == len(exported["network"]), "network size")
    for v, w in zip(config["network"], exported["network"]):
        copy = dict(v)
        if v.get("outletType") == "wk3":
            for k in ("flowPercent", "R_TOT"):
                copy.pop(k, None)
            for k in ("R1", "R2", "Cc"):
                value = float(w[k])
                require(math.isfinite(value) and value > 0., "invalid exported "+k)
                copy[k] = w[k]
        network.append(copy)
    expected = dict(config, solver=dict(solver, cycles=length, outputCycles=length-saved),
                    network=network)
    expected.pop("tuneWindKessel")
    require(exported == expected, "unexpected change in calibrated YAML")


def expected_settings(folder, network, strategy):
    import yaml
    config, inlet = case_setup(network, strategy)
    project = config["project_name"]+"_new.yaml"
    receipt = json.loads((folder/"files.json").read_text())
    require(set(receipt) == {"case.yaml", inlet.name, project, "tuneWK.log", "tuneWK_loads.csv",
                             "tuneWK_validation.log", "hold/hold.yaml", "hold/"+inlet.name,
                             "hold/results/cycle_diagnostics.csv"}, "inventory")
    for file, expected in receipt.items():
        require(sha(folder/file) == expected, f"{file} checksum")
    require(sha(inlet) == receipt[inlet.name] == receipt["hold/"+inlet.name], "changed inflow")
    require(yaml.safe_load((folder/"case.yaml").read_text()) == config, "changed inputs")
    exported = yaml.safe_load((folder/project).read_text())
    optimized = exported["solver"]["cycles"]
    count = max(CASES[network][1], optimized+15)
    fresh = yaml.safe_load((folder/"hold/hold.yaml").read_text())
    require(fresh["solver"]["cycles"] == count and fresh["solver"]["outputCycles"] == count-1,
            "holdout duration")
    fresh["solver"].update(cycles=optimized, outputCycles=exported["solver"]["outputCycles"])
    # Holdout wall, loads, inlet, clock and discretization must be identical.
    expected_solver = dict(exported["solver"], cycle_diagnostics=True)
    require(fresh == dict(exported, solver=expected_solver), "holdout altered physical parameters")
    opts = config["tuneWindKessel"]
    check_export(config, exported)
    return config, exported, opts, count, receipt


def step_error(v, pd, pulse, side):
    low, high = v["Pmin_"+side], v["Pmax_"+side]
    return abs(low-pd)/pd, abs(high-low-pulse)/pulse


def forward(folder, config, n, count, pd, pulse, target, side):
    rows = read(folder/"hold/results/cycle_diagnostics.csv")
    require(len(rows) == n*count, "missing holdout periods")
    records, worst, total_steps = {}, 0., 0
    for i, raw in enumerate(rows):
        cycle, vessel = i//n+1, i % n
        terminal = config["network"][vessel].get("outletType") == "wk3"
        require(bool(raw["Pc_start"]) == terminal == bool(raw["Pc_end"]), "WK3 presence")
        r = numbers({k: v for k, v in raw.items() if v != ""})
        records[cycle, vessel] = r
        require(r["cycle"] == cycle and r["vessel"] == vessel, "holdout order")
        near(r["T"], config["solver"].get("Period", 1.), "holdout duration")
        if vessel == 0:
            total_steps += int(r["steps"])
        require(int(r["steps"]) == r["steps"] > 0 and r["steps"] == records[cycle, 0]["steps"],
                "inconsistent vessel clock")
        require(r["V_start"] > 0. and r["V_end"] > 0., "invalid inventory")
        for side_name in ("in", "out"):
            require(r["Pmin_"+side_name] <= r["Pmean_"+side_name] <= r["Pmax_"+side_name],
                    "mean pressure outside cycle range")
        change = r["V_end"]-r["V_start"]
        flux = (r["Qmean_in"]-r["Qmean_out"])*r["T"]
        near(change-flux, r["volume_residual"], "volume ledger", absolute=1.e-18)
        worst = max(worst, abs(change-flux), abs(r["volume_residual"]))
        if cycle == 1 and terminal:
            v = config["network"][vessel]
            near(r["Pc_start"], float(v.get("PcInit", v.get("Pinit", 0.))), "initial capacitor",
                 absolute=1.e-7)
        if cycle > 1:
            near(r["V_start"], records[cycle-1, vessel]["V_end"], "inventory continuity")
            if terminal:
                near(r["Pc_start"], records[cycle-1, vessel]["Pc_end"], "capacitor continuity")
    require(worst < 1.e-15, "vessel mass imbalance")
    network = config["network"]
    ends = [i for i, v in enumerate(network) if v.get("outletType") == "wk3"]
    nodes = {v["sn"] for v in network} & {v["tn"] for v in network}
    max_gap = max_net = 0.
    for j in range(1, count+1):
        cycle = [records[j, i] for i in range(n)]
        for node in nodes:
            qout = sum(v["Qmean_in"] for v, w in zip(cycle, network) if w["sn"] == node)
            qin = sum(v["Qmean_out"] for v, w in zip(cycle, network) if w["tn"] == node)
            max_gap = max(max_gap, abs(qout-qin))
        delta = sum(v["V_end"]-v["V_start"] for v in cycle)
        q = cycle[0]["Qmean_in"]-sum(cycle[i]["Qmean_out"] for i in ends)
        max_net = max(max_net, abs(delta-q*cycle[0]["T"]))
    require(max_gap < 1.e-13 and max_net < 1.e-13, "internal junction or total mass imbalance")
    errors = [step_error(records[j, target], pd, pulse, side) for j in range(1, count+1)]
    return records, errors, worst, total_steps, max_gap, max_net


def check_shares(groups, config, records, warm, cold, ends):
    opt = config["tuneWindKessel"]
    targets = [float(config["network"][v]["flowPercent"]) for v in ends]
    total = sum(targets)
    targets = {i: value/total for i, value in zip(ends, targets)}
    for (stage, iteration, cycle), group in groups.items():
        for item in group:
            i = int(item["vessel"])
            f = item["Qmean"]/item["Qmean_in"]
            near(item["requested_fraction"], targets[i], "requested flow split")
            near(item["measured_fraction"], f, "measured split")
            near(item["split_error"], abs(f/targets[i]-1.), "split residual", absolute=1.e-13)
            if stage == "cold":
                near(item["Qmean_in"], records[cycle, 0]["Qmean_in"], "accepted inlet flux")
    tol = opt["splitTol"]
    relaxation = opt.get("splitRelaxation", 1.)
    changes = 0
    weight = targets
    for i, w in enumerate(warm):
        for j in range(1, int(w["cycles"])+1):
            group = groups["warm", i, j]
            for item in group:
                near(item["fraction"], weight[item["vessel"]], "effective conductance weight")
        done = max(w["Pd_error"], w["Pulse_error"]) < opt.get("tolerance", .01)
        if done and max(item["split_error"] for item in group) >= tol:
            require(i+1 < len(warm), "split goal missed on warm run")
            near(w["RT"], warm[i+1]["RT"], "split changed RT")
            near(w["CT"], warm[i+1]["CT"], "split changed CT")
            # These networks stay in the positive R2 region without backtracking.
            scaled = {r["vessel"]: r["fraction"]*(r["requested_fraction"]/r["measured_fraction"])**relaxation
                      for r in group}
            weight = {k: v/sum(scaled.values()) for k, v in scaled.items()}
            changes += 1
    for j in range(1, len(cold)+1):
        group = groups["cold", len(warm)-1, j]
        for item in group:
            near(item["fraction"], weight[item["vessel"]], "cold weight changed")
    require(max(item["split_error"] for item in group) < tol, "cold split goal missed")
    return changes


def inlet_statistics(path, period, opt):
    """Composite Gauss quadrature for periodic RC initial pressure.

    Each trial uses one common R2*C (Eq. 21). Cache the scalar convolution
    across outlets, and scale by the requested fraction and distal R.
    """
    import numpy as np
    data = np.loadtxt(path)
    require(data.ndim == 2 and data.shape[1] == 2 and np.isfinite(data).all(),
            "inflow data")
    t, q = data.T
    require(t[0] == 0. and t[-1] <= period and (np.diff(t) > 0.).all(), "inflow phase")
    if t[-1] < period:
        t, q = np.r_[t, period], np.r_[q, q[0]]
    mean = np.sum(.5*np.diff(t)*(q[1:]+q[:-1]))/period
    span = opt.get("deltaT", abs(t[np.argmax(q)]-t[np.argmin(q)]))
    require(mean > 0. and 0. < span < period and np.ptp(q) > 0., "inflow drive")
    points, weights = np.polynomial.legendre.leggauss(10)
    x = .5*(points+1.)
    z = t[:-1, None]+np.diff(t)[:, None]*x-period
    a = .5*np.diff(t)[:, None]*weights*(q[:-1, None]+np.diff(q)[:, None]*x)

    def convolution(tau):
        return np.sum(a*np.exp(z/tau))/(-tau*np.expm1(-period/tau))

    return mean, np.ptp(q)*span, convolution


def check_iterations(folder, config, warm, groups, ends):
    """Verify thermal starting states and Xiao updates independently."""
    opt = config["tuneWindKessel"]
    mode = opt.get("warmStart", "carry")
    vessels = config["network"]
    period = config["solver"].get("Period", 1.)
    mean, volume, convolution = inlet_statistics(folder/vessels[0]["inlet file"], period, opt)
    pd, ps = opt["Pd"], opt["Ps"]
    pout = float(vessels[ends[0]].get("Pout", 0.))
    near(warm[0]["RT"], (opt.get("Pm", pd+(ps-pd)/3.)-pout)/mean, "initial resistance")
    expected = opt["tau"]/warm[0]["RT"] if "tau" in opt else volume/(ps-pd)
    near(warm[0]["CT"], expected, "initial total compliance", absolute=1.e-20)
    request = {i: float(vessels[i].get("flowPercent", 1.)) for i in ends}
    total = sum(request.values())
    last = {i: float(vessels[i].get("PcInit", vessels[i].get("Pinit", 0.))) for i in ends}
    peak = 0.
    shift = {}
    for i, w in enumerate(warm):
        seed = mode == "inlet_shift" or (i == 0 and mode == "inlet_periodic")
        if seed:
            factor = convolution(w["Cp"]*w["RT"])
        for cycle in range(1, int(w["cycles"])+1):
            for item in groups["warm", i, cycle]:
                k = int(item["vessel"])
                expected = last[k]
                if seed and cycle == 1:
                    value = pout+item["R2"]*(request[k]/total)*factor
                    expected = value if i == 0 else expected+(value-shift[k])
                    shift[k] = value
                peak = max(peak, abs(item["Pc_start"]-expected))
                last[k] = item["Pc_end"]
        if i+1 == len(warm):
            break
        error = max(w["Pd_error"], w["Pulse_error"])
        if error < opt.get("tolerance", .01):
            require("splitTol" in opt, "unexpected pressure re-evaluation")
        elif opt.get("update", "xiao") == "xiao":
            near(warm[i+1]["RT"], w["RT"]+(pd-w["Pd"])/mean, "Xiao Eq. 22")
            ct = w["CT"]+volume*(w["Pulse"]-(ps-pd))/w["Pulse"]**2
            near(warm[i+1]["CT"], ct, "Xiao Eq. 23", absolute=1.e-20)
        else:
            low = max(r["fraction"]*r["R1"] for r in groups["warm", i, 1])
            for name, floor in (("RT", low), ("CT", w["C0ALL"])):
                ratio = (warm[i+1][name]-floor)/(w[name]-floor)
                require(1./1.5-1.e-12 <= ratio <= 1.5+1.e-12, "Broyden step cap")
    require(peak < 1.e-7, "capacitor starting values or carry-over changed")
    return float(peak)


def check_loads(folder, config, exported, warm, cold, records, pd):
    vessels = config["network"]
    ends = [i for i, v in enumerate(vessels) if v.get("outletType") == "wk3"]
    period = config["solver"].get("Period", 1.)
    n = len(warm)-1
    groups = {("warm", i, j): [] for i, w in enumerate(warm) for j in range(1, int(w["cycles"])+1)}
    groups.update({("cold", n, j): [] for j in range(1, len(cold)+1)})
    maximum_replay = maximum_pc = maximum_mean = 0.
    for raw in read(folder/"tuneWK_loads.csv"):
        r = replay_stats(raw, pd, period)
        key = r["stage"], r["iter"], r["cycle"]
        require(key in groups and r["vessel"] in ends, "unmatched load")
        groups[key].append(r)
        maximum_replay = max(maximum_replay, abs(r["replay_error"]))
        v = int(r["vessel"])
        w = warm[int(r["iter"])]
        near(r["R1"]+r["R2"], w["RT"]/r["fraction"], "Xiao Eq. 14")
        near(r["tau"], w["Cp"]*w["RT"], "Xiao Eq. 21")
        if r["stage"] == "cold":
            z = records[r["cycle"], v]
            require(r["steps"] == z["steps"], "clock changed on replay")
            for field in ("R1", "R2", "Cc"):
                near(r[field], float(exported["network"][v][field]), "exported "+field)
            near(r["Qmean"], z["Qmean_out"], "cold mean flux", absolute=1.e-16)
            maximum_mean = max(maximum_mean, abs(r["Pmean"]-z["Pmean_out"]))
            maximum_pc = max(maximum_pc, abs(z["Pc_start"]-r["Pc_start"]), abs(z["Pc_end"]-r["Pc_end"]))
    for key, group in groups.items():
        require(sorted(v["vessel"] for v in group) == ends, f"missing loads in {key}")
        near(sum(v["fraction"] for v in group), 1., "normalized splits")
        require(len({v["steps"] for v in group}) == 1, "inconsistent step count")
    require(maximum_mean < 1.e-6 and maximum_pc < 1.e-7, "independent cold run changed")
    maxres = {key: max(v["residual"] for v in group) for key, group in groups.items()}
    warm_steps = sum(int(z[0]["steps"]) for k, z in groups.items() if k[0] == "warm")
    cold_steps = sum(int(z[0]["steps"]) for k, z in groups.items() if k[0] == "cold")
    corrections = (check_shares(groups, config, records, warm, cold, ends)
                   if "splitTol" in config["tuneWindKessel"] else 0)
    seed_error = check_iterations(folder, config, warm, groups, ends)
    return dict(warm_steps=warm_steps, cold_steps=cold_steps, corrections=corrections,
                warm_start_difference_pa=seed_error,
                load_warm=maxres["warm", n, warm[-1]["cycles"]],
                load_cold=maxres["cold", n, len(cold)], replay_pa=maximum_replay,
                capacitor_difference_pa=maximum_pc, mean_difference_pa=maximum_mean), maxres


def analyse(folder, network, strategy):
    config, exported, opts, count, receipt = expected_settings(folder, network, strategy)
    vessels = config["network"]
    target = next(i for i, v in enumerate(vessels)
                  if v["label"] == opts.get("targetVessel", vessels[0]["label"]))
    side = "out" if opts.get("targetSide", "inlet") == "outlet" else "in"
    pd = opts["Pd"]
    pulse = opts["Ps"]-pd
    tol = opts.get("tolerance", .01)
    period_tol = opts.get("periodicTol", min(.001, tol*.1))
    lo = opts.get("loadTol", math.inf)
    split_tol = opts.get("splitTol", math.inf)
    final_tol = opts.get("finalLoadTol", min(.1*period_tol, .01*tol, .1*split_tol)
                         if strategy != "legacy" else math.inf)
    records, errors, worst, hold_steps, gap, net = forward(
        folder, config, len(vessels), count, pd, pulse, target, side)
    warm = [numbers(row) for row in read(folder/"tuneWK.log", True)]
    cold = read(folder/"tuneWK_validation.log")
    require(len(cold) == exported["solver"]["cycles"], "wrong cold duration")
    stats, maxres = check_loads(folder, config, exported, warm, cold, records, pd)
    for i, row in enumerate(warm):
        near(row["CT"]-row["C0ALL"], row["Cp"], "Xiao Eq. 18")
        near(row["Ps"]-row["Pd"], row["Pulse"], "systolic pressure")
        near(row["Pd_error"], abs(row["Pd"]-pd)/pd, "warm diastolic error")
        near(row["Pulse_error"], abs(row["Pulse"]-pulse)/pulse, "warm pulse error")
        require(row["iter"] == i and row["drift"] < period_tol and
                maxres["warm", i, row["cycles"]] < lo, "incomplete calibration iteration")
    matching = 0.
    for j, row in enumerate(cold, 1):
        # Infinite first drift is intentional, because there is no preceding beat.
        if j == 1:
            require(math.isinf(float(row["drift"])), "initial drift")
            row = dict(row, drift="0")
        c = numbers(row)
        r = records[j, target]
        require(c["cycle"] == j, "unexpected cold cycle number")
        for label, which in (("Pd", "min"), ("Ps", "max")):
            matching = max(matching, abs(r["P"+which+"_"+side]-c[label]))
        near(c["Pd_error"], errors[j-1][0], "restarted diastolic error", absolute=1.e-11)
        near(c["Pulse_error"], errors[j-1][1], "restarted pulse error", absolute=1.e-11)
        if j > 1:
            old = records[j-1, target]
            low = r["Pmin_"+side]-old["Pmin_"+side]
            high = r["Pmax_"+side]-old["Pmax_"+side]
            near(c["drift"], max(abs(low)/pd, abs(high-low)/pulse), "extrema drift", absolute=1.e-11)
    require(matching < 1.e-7, "independent verification diverged")
    require(max(warm[-1]["Pd_error"], warm[-1]["Pulse_error"], *errors[len(cold)-1]) < tol and
            float(cold[-1]["drift"]) < period_tol, "pressure target missed")
    require(max(stats["load_warm"], stats["load_cold"]) < min(lo, final_tol), "load threshold missed")
    tail = errors[len(cold)-1:]
    after = max(max(pair) for pair in tail)
    first_miss = next((j for j, pair in enumerate(tail, len(cold)) if max(pair) >= tol), "")
    steps = stats["warm_steps"]+stats["cold_steps"]
    result = dict(network=network, strategy=strategy, tolerance=tol,
                  evaluations=len(warm), warm=int(sum(v["cycles"] for v in warm)),
                  cold=len(cold), tuning_steps=steps, holdout=count, holdout_steps=hold_steps,
                  release_pd_error=tail[0][0], release_pulse_error=tail[0][1],
                  final_pd_error=tail[-1][0], final_pulse_error=tail[-1][1],
                  max_tail_error=after, first_miss=first_miss, volume_residual_m3=worst,
                  junction_flow_residual_m3_s=gap, network_volume_residual_m3=net,
                  extrema_difference_pa=matching, RT=warm[-1]["RT"], CT=warm[-1]["CT"], **stats)
    outlets, branch = [], 0
    for i, v in enumerate(exported["network"]):
        if v.get("outletType") != "wk3":
            continue
        paper = TUBE.get(network)
        if network == "xiao20":
            name, _, _, _, _, r1, r2, cap, _ = BRANCHES[branch]
            require(v["label"] == name, "branch order")
            paper = (r1*1.e7, r2*1.e8, cap*1.e-10)
        ratio = records[count, i]["Qmean_out"]/records[count, 0]["Qmean_in"]
        out = dict(network=network, strategy=strategy, vessel=i, label=v["label"],
                   prescribed_fraction=vessels[i].get("flowPercent", 1.), measured_fraction=ratio)
        for j, name in enumerate(("R1", "R2", "Cc")):
            out[name] = float(v[name])
            out[name+"_paper"] = paper[j] if paper else ""
            out[name+"_relative_change"] = out[name]/paper[j]-1. if paper else ""
        outlets.append(out)
        branch += 1
    result["max_split_error"] = max(abs(float(v["prescribed_fraction"])-v["measured_fraction"])
                                    for v in outlets)
    total_target = sum(float(out["prescribed_fraction"]) for out in outlets)
    split_errors = [max(abs(records[j, out["vessel"]]["Qmean_out"] /
                            records[j, 0]["Qmean_in"]*total_target/float(out["prescribed_fraction"])-1.)
                        for out in outlets) for j in range(1, count+1)]
    eligible = max(config["solver"]["cycles"], opts.get("minCycles", 2),
                   opts.get("coldMinCycles", 0))
    first_ready = next((j for j in range(eligible, len(cold)+1)
                        if max(errors[j-1]) < tol and float(cold[j-1]["drift"]) < period_tol
                        and maxres["cold", len(warm)-1, j] < min(lo, final_tol)
                        and split_errors[j-1] < split_tol), None)
    require(first_ready == len(cold), "wrong cold acceptance cycle")
    result["split_tolerance"] = opts.get("splitTol", "")
    result["tail_split_error"] = max(split_errors[len(cold)-1:])
    result["final_split_error"] = split_errors[-1]
    require(result["tail_split_error"] < split_tol, "split missed on longer holdout")
    convergence = [dict(network=network, strategy=strategy, cycle=i, error_pd=d, error_pulse=p,
                        error_split=split_errors[i-1],
                        released=int(i == len(cold)), load=maxres.get(("cold", len(warm)-1, i), ""))
                   for i, (d, p) in enumerate(errors, 1)]
    return result, outlets, convergence, receipt


def report(directory, destination):
    manifest = json.loads((directory/"manifest.json").read_text())
    require(manifest["sources"] == source_ids(), "source changed since the sweep")
    cases, endpoints, history, files = [], [], [], {}
    for name in manifest["cases"]:
        for strategy in manifest["strategies"]:
            if not applies(name, strategy):
                continue
            result, loads, cycles, receipt = analyse(directory/name/strategy, name, strategy)
            cases.append(result)
            endpoints.extend(loads)
            history.extend(cycles)
            files[name+"/"+strategy] = receipt
    destination.mkdir(parents=True, exist_ok=True)
    write_table(destination/"cases.csv", cases)
    write_table(destination/"terminals.csv", endpoints)
    write_table(destination/"holdout.csv", history)
    misses = [r["network"]+"/"+r["strategy"] for r in cases if r["first_miss"] != ""]
    bundle = dict(manifest=manifest, input_hashes=files, audit=sha(Path(__file__)),
                  runs=len(cases), replays=len(history), misses=misses,
                  outputs={name: sha(destination/name) for name in
                           ("cases.csv", "terminals.csv", "holdout.csv")})
    (destination/"summary.json").write_text(json.dumps(bundle, indent=2, sort_keys=True)+"\n")
    print(len(cases), "calibrations,", len(history), "independent cycles, later misses", misses)
    if any(not name.endswith("/loose_shift") for name in misses):
        raise ValueError("a normal strategy missed the pressure goal on longer follow-up")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--output", default=REPORT, type=Path)
    args = parser.parse_args()
    report(args.directory, args.output)
