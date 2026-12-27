"""Exercise warm WK3 estimates, accepted outlet replay and the cold restart."""
import csv
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory


PULSE = [(0., 4.6), (.055, 3.7), (.11, 7.2), (.16, 12.8), (.2, 13.5),
         (.29, 11.8), (.4, 7.), (.56, 6.2), (.73, 4.3), (.97, 4.15)]


def model(method="explicit_euler", fixed=False):
    return dict(
        project_name="tiny", outputDir="results", write_results=["P", "Q"],
        blood=dict(rho=1060., mu=.004),
        solver=dict(Ccfl=.85, cycles=2, Period=1.1, OUTPUTNSTEP=10, outputCycles=1,
                    **({"nsteps": 512} if fixed else {})),
        network=[dict(label="tube", sn=1, tn=2, L=.126, M=4, E=700000., R0=.003,
                      h0=.0003, Pd=10900, gamma_profile=2, inlet="Q", R1=2.4875e8,
                      R2=1.8697e9, Cc=1.7529e-10, Pout=500., PcInit=2000.,
                      wk3_integration=method, outletType="wk3", **{"inlet file": "trace.dat"})],
        tuneWindKessel=dict(Pd=10900., Ps=16700., targetSide="outlet", warmStart="inlet_shift",
                           loadTol=.0002, coldMinCycles=11))


def check(ok, why):
    if not ok:
        raise AssertionError(why)


def close(a, b, tol=1.e-8):
    check(math.isfinite(a) and abs(a-b) <= tol, (a, b))


def run(work, cfg, error=None):
    (work/"case.json").write_text(json.dumps(cfg))
    result = subprocess.run([str(EXE), "-i", "case.json"], cwd=work, capture_output=True,
                            text=True, timeout=30)
    check((result.returncode == 0) == (error is None), result.stdout + result.stderr)
    if error:
        check(error in result.stderr, result.stderr)
    check(not list(work.rglob(".artery-run-*")), "staged output left behind")


def inlet_pc(row):
    # Integrating factor evaluated as a sum of segment antiderivatives.
    t, tau = 1.1, row["tau"]
    integral = 0.
    for (a, q), (b, s) in zip(PULSE, PULSE[1:]+[(t, PULSE[0][1])]):
        offset = (s-q)*tau/(b-a)
        integral += (s-offset)*math.exp((b-t)/tau) - (q-offset)*math.exp((a-t)/tau)
    return row["Pout"] + row["R2"]*1.e-6*integral/(1.-math.exp(-t/tau))


def check_forward(work, text, cold):
    # Fresh executable reading the actual serialized load. Oversize stride
    # demonstrates independence from cell output and from outputCycles.
    again = work/"rerun"
    again.mkdir(exist_ok=True)
    (again/"trace.dat").write_bytes((work/"trace.dat").read_bytes())
    diagnostic, count = re.subn(r"OUTPUTNSTEP:\s+10\b",
                                "OUTPUTNSTEP: 1000000, cycle_diagnostics: true", text)
    check(count == 1, text)
    (again/"rerun.yaml").write_text(diagnostic)
    subprocess.run([str(EXE), "-i", "rerun.yaml"], cwd=again, capture_output=True,
                   text=True, timeout=30, check=True)
    with (again/"results/cycle_diagnostics.csv").open() as f:
        forward = list(csv.DictReader(f))
    with (work/"tuneWK_validation.log").open() as f:
        validation = list(csv.DictReader(f, delimiter="\t"))
    check(len(forward) == len(validation) == len(cold), "missing independent cold cycles")
    for i, (r, v, a) in enumerate(zip(forward, validation, cold), 1):
        check(int(r["cycle"]) == i and int(r["steps"]) == a["steps"], r)
        close(float(r["Pmin_out"]), float(v["Pd"]))
        close(float(r["Pmax_out"]), float(v["Ps"]))
        close(float(r["Pmean_out"]), a["Pmean"], 1.e-6)
        close(float(r["Qmean_out"]), a["Qmean"], 1.e-17)
        close(float(r["Pc_start"]), a["Pc_start"])
        close(float(r["Pc_end"]), a["Pc_end"])
        close(float(r["volume_residual"]), 0., 1.e-16)
        volume_change = float(r["V_end"]) - float(r["V_start"])
        close(volume_change, (float(r["Qmean_in"])-a["Qmean"])*1.1, 1.e-16)
        if i > 1:
            close(float(r["V_start"]), float(forward[i-2]["V_end"]), 1.e-19)


def audit(work, method, mode):
    cfg = model(method, method == "exponential_mean")
    cfg["tuneWindKessel"]["warmStart"] = mode
    run(work, cfg)
    text = (work/"tiny_new.yaml").read_text()
    check("tuneWindKessel" not in text and re.search(r"PcInit:\s+2000\b", text), text)
    check(re.search(r"cycles:\s+11\b", text) and re.search(r"outputCycles:\s+10\b", text), text)
    with (work/"tuneWK_loads.csv").open() as f:
        rows = [{k: (v if k in ("stage", "method") else float(v)) for k, v in r.items()}
                for r in csv.DictReader(f)]
    with (work/"tuneWK.log").open() as f:
        next(f)
        iterations = list(csv.DictReader(f, delimiter="\t"))
    cold = [r for r in rows if r["stage"] == "cold"]
    check(len(cold) == 11 and len(iterations) > 1, "missing warm or cold cycles")
    close(cold[0]["Pc_start"], 2000.)
    check_forward(work, text, cold)
    previous = None
    for r in rows:
        check(r["method"] == method and r["vessel"] == 0, r)
        close(r["T"], 1.1)
        close(r["tau"], r["Cc"]*r["R2"])
        close(r["replay_error"], 0.)
        if method == "exponential_mean":
            close(r["steps"], 512.)
            close(r["retained"], math.exp(-1.1/r["tau"]))
        else:
            check(0 < r["retained"] < math.exp(-1.1/r["tau"]), r)
        if previous is None:
            close(r["Pc_start"], inlet_pc(r))
        elif previous["stage"] == r["stage"]:
            delta = 0.
            if mode == "inlet_shift" and r["iter"] != previous["iter"]:
                delta = inlet_pc(r) - inlet_pc(previous)
            close(r["Pc_start"], previous["Pc_end"] + delta)
        previous = r
        change = r["Pc_end"] - r["Pc_start"]
        close(r["Pc_periodic"], r["Pc_start"] + change/(1.-r["retained"]))
        mean_p = r["Pout"]+(r["R1"]+r["R2"])*r["Qmean"]
        close(r["Pmean_periodic"], mean_p)
        close(r["Pmean"], mean_p - r["tau"]*change/1.1)
        residual = max(abs(change), abs(r["Pc_periodic"]-r["Pc_end"]), abs(mean_p-r["Pmean"]))
        close(r["residual"], residual/10900., 1.e-13)
    for i, summary in enumerate(iterations):
        group = [r for r in rows if r["stage"] == "warm" and r["iter"] == i]
        check(len(group) == int(summary["cycles"]) and group[-1]["residual"] < .0002, group)
    check(cold[-1]["residual"] < .0002, cold[-1])


def broyden(work, method):
    # Deliberately large initial C exercises the log step limit. Independently
    # update the *inverse* Jacobian using Sherman-Morrison, with SI inputs.
    cfg = model(method, method == "exponential_mean")
    cfg["tuneWindKessel"].update(update="broyden", tau=1.25, tolerance=.0005,
                               periodicTol=.00005, maxCycles=60)
    run(work, cfg)
    with (work/"tuneWK.log").open() as f:
        next(f)
        log = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f, delimiter="\t")]
    with (work/"tuneWK_loads.csv").open() as f:
        loads = list(csv.DictReader(f))
    rmin = float(loads[0]["R1"])
    mean = sum((b-a)*.5e-6*(q+s)
               for (a, q), (b, s) in zip(PULSE, PULSE[1:]+[(1.1, PULSE[0][1])]))/1.1
    volume = (13.5-3.7)*1.e-6*(.2-.055)
    first = log[0]
    inverse = [[10900./((first["RT"]-rmin)*mean), 0.],
               [0., -5800.*volume/(first["Cp"]*first["Pulse"]**2)]]

    def mul(a, x):
        return [sum(c*b for c, b in zip(row, x)) for row in a]

    def residual(r):
        return [r["Pd"]/10900.-1., r["Pulse"]/5800.-1.]

    clipped = free = 0
    for current, following in zip(log, log[1:]):
        err = residual(current)
        step = [-v for v in mul(inverse, err)]
        scale = min(1., math.log(1.5)/max(map(abs, step)))
        clipped += scale < 1.
        free += scale == 1.
        s = [math.log((following["RT"]-rmin)/(current["RT"]-rmin)),
             math.log(following["Cp"]/current["Cp"])]
        for actual, wanted in zip(s, step):
            close(actual, scale*wanted, 1.e-10)
        y = [a-b for a, b in zip(residual(following), err)]
        hy = mul(inverse, y)
        z = mul(zip(*inverse), s)
        divisor = sum(a*b for a, b in zip(s, hy))
        for i, row in enumerate(inverse):
            for j in range(2):
                row[j] += (s[i]-hy[i])*z[j]/divisor
    check(clipped >= 1 and free >= 1, "expected capped and full steps")
    for stage in ("cold", "warm"):
        last = [r for r in loads if r["stage"] == stage][-1]
        check(float(last["residual"]) < .000005, last)
    check(max(log[-1]["Pd_error"], log[-1]["Pulse_error"]) < .0005, log[-1])


def check_faces(work):
    # Tapered resting state above the reference pressure, then a periodic
    # triangular pulse. Face channels always contain both ends, independent
    # of the selected cell centres or the coordinate origin.
    cfg = model()
    del cfg["tuneWindKessel"]
    cfg["write_results"] = ["Pface", "Qface", "Aface", "P"]
    cfg["solver"].update(Period=.02, nsteps=64, cycles=2, outputCycles=0, OUTPUTNSTEP=1,
                         output_precision="roundtrip", output_cycle_end=True, cycle_diagnostics=True)
    v = cfg["network"][0]
    for key in ("E", "R0", "h0"):
        del v[key]
    v.update(reference_wave_speed=dict(speed=13.3, radius=.0005, exponent=.3), M=8,
             Pinit=11500., PcInit=11500., Pout=11500., Pd=9500., Rp=.0152, Rd=.0099,
             outputIndex=[.5], inlet_sampling="mean")
    trace = work/"trace.dat"
    for peak in (0., 1.e-5):
        trace.write_text(f"0 0\n0.007 {peak}\n0.02 0\n")
        run(work, cfg)
        runs = work/"results"
        channels = [[tuple(map(float, line.split()))
                     for line in (runs/f"tube_{key}face.dat").read_text().splitlines()]
                    for key in ("P", "Q", "A")]
        check(all(len(series) == 256 for series in channels), "missing face sample")
        check(len((runs/"tube_P.dat").read_text().splitlines()) == 128, "centre selection changed")
        with (runs/"cycle_diagnostics.csv").open() as f:
            records = list(csv.DictReader(f))
        check(len(records) == 2, "incomplete cycles")
        for i, ((t, x, p), (tq, xq, q), (ta, xa, a)) in enumerate(zip(*channels)):
            close(t, (i//2+1)*.02/64, 1.e-15)
            close(x, .126 if i % 2 else 0.)
            check((t, x) == (tq, xq) == (ta, xa), "face output coordinates")
            radius = v["Rd"] if i % 2 else v["Rp"]
            beta = 2.*1060.*(13.3/(2000.*radius)**.3)**2
            close(p, 9500.+beta*(math.sqrt(a/math.pi)/radius-1.))
            if not peak:
                close(p, 11500., 1.e-6)
                close(q, 0., 1.e-14)
        for j, row in enumerate(records):
            close(float(row["Qmean_in"]), peak/2., 1.e-16)
            for i, side in enumerate(("in", "out")):
                ps, qs = [[r[2] for r in data[128*j+i:128*(j+1):2]] for data in channels[:2]]
                close(float(row["Pmin_"+side]), min(ps))
                close(float(row["Pmax_"+side]), max(ps))
                close(float(row["Pmean_"+side]), sum(ps)/64)
                close(float(row["Qmean_"+side]), sum(qs)/64, 1.e-16)
                close(float(row["volume_residual"]), 0., 1.e-16)
    law = v["reference_wave_speed"]
    for invalid in (dict(speed=0.), dict(radius=-1.), dict(exponent=".nan"), dict(alpha=.5)):
        v["reference_wave_speed"] = dict(law, **invalid)
        run(work, cfg, "reference_wave_speed")
    v["reference_wave_speed"] = law
    v["E"] = 1.e6
    run(work, cfg, "reference_wave_speed")


def check_shares(work, update, damping):
    cfg = model("exponential_mean", False)
    cfg["solver"]["OMP_NUM_THREADS"] = 1
    cfg["tuneWindKessel"].update(update=update, splitTol=.0005, splitRelaxation=damping, maxIter=32)
    stem = cfg["network"][0]
    for i, (length, radius, target) in enumerate([(.045, .0028, .65), (.13, .0018, .35)]):
        branch = stem.copy()
        del branch["inlet"], branch["inlet file"]
        branch.update(label=f"outlet{i}", sn=2, tn=i+3, L=length, R0=radius, h0=.00025,
                      M=5+i, R1=1.e8, R2=1.9e9, flowPercent=target,
                      wk3_integration="explicit_euler" if i else "exponential_mean")
        cfg["network"].append(branch)
    for key in ("outletType", "R1", "R2", "Cc", "PcInit", "Pout", "wk3_integration"):
        del stem[key]
    stem.update(L=.055, R0=.0039, h0=.00042, inlet_sampling="mean")
    run(work, cfg)
    result = (work/"tiny_new.yaml").read_text()
    check("flowPercent" not in result and "tuneWindKessel" not in result, result)
    with (work/"tuneWK.log").open() as f:
        next(f)
        iterations = list(csv.DictReader(f, delimiter="\t"))
    with (work/"tuneWK_loads.csv").open() as f:
        rows = list(csv.DictReader(f))
    groups = {}
    for row in rows:
        r = {key: float(value) for key, value in row.items() if key not in ("method", "stage")}
        close(r["measured_fraction"], r["Qmean"]/r["Qmean_in"], 1.e-12)
        close(r["split_error"], abs(r["measured_fraction"]/r["requested_fraction"]-1.), 1.e-12)
        close(r["requested_fraction"], (.65, .35)[int(r["vessel"])-1])
        check(r["R2"] > 0., "nonpositive R2")
        groups.setdefault((row["stage"], int(r["iter"]), int(r["cycle"])), []).append(r)
    updates = 0
    for i, end in enumerate(iterations):
        final = groups["warm", i, int(end["cycles"])]
        close(sum(r["fraction"] for r in final), 1., 1.e-12)
        for r in final:
            close((r["R1"]+r["R2"])*r["fraction"]/float(end["RT"]), 1., 1.e-12)
        if i+1 == len(iterations):
            break
        if max(float(end[k]) for k in ("Pd_error", "Pulse_error")) < .01:
            # A share correction preserves both totals. Check the normalized
            # conductances independently, including the relaxed update.
            check(max(r["split_error"] for r in final) >= .0005, "unnecessary correction")
            for key in ("RT", "CT"):
                check(iterations[i+1][key] == end[key], "split correction changed totals")
            g = [r["fraction"]*(r["requested_fraction"]/r["measured_fraction"])**damping
                 for r in final]
            for r, weight in zip(groups["warm", i+1, 1], g):
                close(r["fraction"], weight/sum(g), 1.e-12)
            updates += 1
    check(updates > 0, "flow share test did not require a correction")
    for r in final + rows[-2:]:
        check(float(r["split_error"]) < .0005, "warm or cold share target missed")
    if update == "broyden":
        cfg["tuneWindKessel"]["maxIter"] = len(iterations)-1
        run(work, cfg, "maxIter exhausted")
        check((work/"tiny_new.yaml").read_text() == result, "partial split solution was released")


def main(work):
    check_faces(work)
    (work/"trace.dat").write_text("".join(f"{t} {q*1.e-6}\n" for t, q in PULSE))
    default = model()
    default["tuneWindKessel"] = dict(Pd=10900., Ps=16700., targetSide="outlet")
    run(work, default)
    check(not (work/"tuneWK_loads.csv").exists(), "load audit must be optional")
    files = ["tiny_new.yaml", "tuneWK.log", "tuneWK_validation.log"]
    original = [(work/f).read_bytes() for f in files]
    default["tuneWindKessel"].update(reportLoads=True, warmStart="carry")
    run(work, default)
    check(original == [(work/f).read_bytes() for f in files], "audit changed default results")
    for method in ("explicit_euler", "exponential_mean"):
        broyden(work, method)
        for mode in ("inlet_periodic", "inlet_shift"):
            audit(work, method, mode)
    check_shares(work, "xiao", .65)
    check_shares(work, "broyden", 1.)
    files.append("tuneWK_loads.csv")
    original = [(work/f).read_bytes() for f in files]
    for options, error in [
        (dict(splitTol=.001), "multiple WK3 outlets"),
        (dict(splitTol=0.), "splitTol"),
        (dict(splitTol=1.), "splitTol"),
        (dict(splitRelaxation=.5), "splitRelaxation"),
        (dict(splitTol=.01, splitRelaxation=1.5), "splitRelaxation"),
        (dict(update="secant"), "tuneWindKessel.update"),
        (dict(finalLoadTol=-.1), "finalLoadTol"),
        (dict(finalLoadTol=".nan"), "finalLoadTol"),
        (dict(finalLoadTol=1.e-20, coldMinCycles=2, maxCycles=8), "WK3 loads"),
        (dict(warmStart="unknown"), "warmStart"),
        (dict(reportLoads=2), "reportLoads"),
        (dict(loadTol=0.), "loadTol"),
        (dict(loadTol=".nan"), "loadTol"),
        (dict(coldMinCycles=1), "coldMinCycles"),
        (dict(coldMinCycles=41), "coldMinCycles"),
        (dict(maxCycles=5, coldMinCycles=2, loadTol=1.e-16), "WK3 loads"),
    ]:
        cfg = model()
        cfg["tuneWindKessel"].update(options)
        run(work, cfg, error)
        check(original == [(work/f).read_bytes() for f in files], "failure overwrote previous result")


if __name__ == "__main__":
    EXE = Path(sys.argv[1]).resolve()
    with TemporaryDirectory() as directory:
        main(Path(directory))
