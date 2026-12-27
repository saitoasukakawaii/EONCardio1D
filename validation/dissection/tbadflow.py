"""TBADFlow three-phantom transfer experiment with unshifted internal P and Q.

Run as described in tbadflow.md. Only the measured total proximal descending
flow and distal catheter pressure drive the simulation. No subject-level
information or external downloads are required by the solver.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np

import tbadflow_data as data
from orifice import inertance

# First MRI frame, mm^2. S9 columns TL1..5, FL1..5, DAo_dist.
AREA = {"OR": [339.1, 182., 118.8, 73.5, 62.3, 517.4, 587.7, 540.3, 551.5, 569.5, 444.7],
        "EN": [253.7, 148.9, 97.3, 83.7, 57.2, 490.5, 489.6, 475.1, 477., 450.2, 398.5],
        "EX": [272.2, 151.9, 95., 77.6, 54.3, 428.5, 466.2, 456.2, 477.1, 464.8, 382.9]}
TEARS = {"OR": (228., 227.), "EN": (62., 227.), "EX": (228., 61.)}  # mm^2
# SI. Table S2 and Methods. Use only the magnitude of the static support.
MU, RHO, E, H, SUPPORT = .0042, 1100., 1.2e6, .002, 18.e6
MMHG = 133.32236842105263
# Reduction assumptions, not measured positions. See geometry audit.
X = np.array([.025, .05, .085, .120, .145])
LENGTH, DISTAL = .18, .03
CYCLES = 6
# The MRI and catheter grids are integer divisors of 400.
SAMPLES = 400


def waveform(y):
    values = [[i/len(y), float(v)] for i, v in enumerate(y)]
    return values+[[1., float(y[0])]]


def stations(offset):
    # Displace landmarks along the axis, keeping the tears fixed.
    return X+offset


def model(label, inflow, outlet, cells, offset=0., support=SUPPORT,
          cd=1., flap=0., gamma=9., cfl=.42, cycles=CYCLES, wall_friction=None,
          inertial=False, section_factors=None, wall_kernels=None):
    """No intraluminal catheter data enter geometry, loads or initial state."""
    if cycles < 3:
        raise ValueError("need two complete beats and the previous cycle end")
    areas = AREA[label]
    pd = MMHG*float(outlet[0])
    sigma = .5
    pos = stations(offset)
    dx = LENGTH/cells
    centers = (np.arange(cells)+.5)*dx
    if not (centers[0] < pos[0] < pos[-1] < centers[-1]):
        raise ValueError("measurement sites must lie between cell centers")

    def vessel(name, sn, tn, length, a0, **kw):
        radius = np.sqrt(a0/np.pi)
        beta = E*H/(1-sigma*sigma)/radius+support*radius
        return dict(label=name, sn=sn, tn=tn, L=length, M=len(a0), A0=a0.tolist(),
                    beta=beta.tolist(), Pd=pd, gamma_profile=gamma, **kw)

    def hole(i):
        area = TEARS[label][i]*1.e-6
        # Viscous tube estimate across the flap plus the existing
        # bidirectional orifice loss. No fitted tear coefficients.
        link = dict(id=("entry", "exit")[i], trueNode=1+i, falseNode=3+i,
                    R=8*math.pi*MU*H/area**2, area=area, Cd=cd)
        if inertial:
            link["inertance"] = inertance(RHO, area, H)
        return link

    tubes = [vessel(side, 1+2*i, 2+2*i, LENGTH,
                    np.interp(centers, pos, areas[5*i:5*i+5])*1.e-6)
             for i, side in enumerate(("T", "F"))]
    tubes.append(vessel("D", 2, 5, DISTAL, np.full(cells//6, areas[-1]*1.e-6),
                        outlet=dict(type="pressure", value=waveform(outlet*MMHG))))
    if section_factors is not None:
        factors = np.asarray(section_factors)
        if (factors.shape != (2, 5) or not np.isfinite(factors).all() or not (factors >= 1.).all()
                or gamma != 2. or wall_friction is not None):
            raise ValueError("use a finite (2,5) shape correction >=1 with the parabolic reference")
        for tube, values in zip(tubes[:2], factors):
            # 2 pi (gamma+2) nu = 8 pi chi nu. Effective resistance only.
            tube["gamma_profile"] = (4.*np.interp(centers, pos, values)-2.).tolist()
    solver = dict(scheme="dissection", Period=1., cycles=cycles, Ccfl=cfl, order=2,
                  outputSamples=SAMPLES, outputCycles=cycles-3)
    if wall_friction is not None:
        if wall_friction != "zielke" or gamma != 9.:
            raise ValueError("choose one friction law")
        solver["wall_friction"] = wall_friction
        for tube in tubes:
            del tube["gamma_profile"]
    if wall_kernels is not None:
        from section_kernel import blend
        if (wall_friction != "zielke" or len(wall_kernels) != 2
                or any(len(row) != len(pos) for row in wall_kernels)):
            raise ValueError("expected (2,5) wall kernels with wall_friction=zielke")
        j = np.searchsorted(pos, centers).clip(1, len(pos)-1)
        t = ((centers-pos[j-1])/(pos[j]-pos[j-1])).clip(0., 1.)
        for tube, sections in zip(tubes[:2], wall_kernels):
            tube["wall_kernel"] = [blend(sections[k-1], sections[k], float(w)) for k, w in zip(j, t)]
    return dict(project_name="TBAD-"+label, outputDir="output", blood=dict(rho=RHO, mu=MU, sigma=sigma),
                solver=solver,
                dissection=dict(pairs=[dict(trueLumen="T", falseLumen="F", wall="sqrt",
                                             flapCompliance=flap)],
                                nodeTears=[hole(0), hole(1)],
                                nodeBoundaries=[dict(node=1, type="flow", value=waveform(inflow*1.e-6))]),
                network=tubes)


def interpolate(path, cells, offset, cycles=CYCLES, *, include_distal=False):
    """Read accepted clocks by label and cell index, independent of CSV order."""
    cols = ("time_s", "vessel", "cell", "x_m", "A_m2", "Q_m3_s", "p_Pa")
    with path.open(encoding="utf-8") as file:
        header = next(csv.reader(file))
        raw = np.loadtxt(file, delimiter=",", usecols=[header.index(k) for k in cols],
                         dtype=[(k, "U8" if k == "vessel" else "f8") for k in cols])
    # Convert right-closed snapshots to two complete [0, 1) grids. The
    # preceding cycle ends supply the two phase-zero samples.
    times = np.array([0.]+[k+j/SAMPLES for k in range(cycles-3, cycles) for j in range(1, SAMPLES+1)])
    if len(raw) != len(times)*(2*cells+cells//6):
        raise ValueError("unexpected field row count")
    pos = stations(offset)
    result = []
    for side, m, length in (("T", cells, LENGTH), ("F", cells, LENGTH), ("D", cells//6, DISTAL)):
        r = raw[raw["vessel"] == side]
        idx = np.lexsort((r["cell"], r["time_s"]))
        r = r[idx].reshape(len(times), m)
        x = (np.arange(m)+.5)*length/m
        if (not np.all(r["cell"] == np.arange(m))
                or not np.allclose(r["x_m"], x, rtol=0., atol=2.e-15)
                or not np.all(r["time_s"] == times[:, None])
                or not np.all(r["A_m2"] > 0.)):
            raise ValueError(f"wrong cells or clocks in {side}")
        if side == "D":
            # Use the final accepted DAo cell, not an Euler-predicted port.
            distal = np.stack([r[k][-SAMPLES-1:-1, -1]*scale for k, scale in
                               (("p_Pa", 1./MMHG), ("Q_m3_s", 1.e6), ("A_m2", 1.e6))])
            continue
        j = np.searchsorted(x, pos).clip(1, m-1)
        t = (pos-x[j-1])/(x[j]-x[j-1])
        channels = []
        for key, unit in (("p_Pa", 1./MMHG), ("Q_m3_s", 1.e6), ("A_m2", 1.e6)):
            v = r[key][-2*SAMPLES-1:-1]
            interp = (1.-t)*v[:, j-1]+t*v[:, j]
            channels.append(unit*interp.reshape(2, SAMPLES, 5).transpose(0, 2, 1))
        result.append(channels)
    # [P/Q/A, previous/current, TL/FL, site, phase]
    values = np.array(result).transpose(1, 2, 0, 3, 4)
    if not np.isfinite(values).all():
        raise ValueError("non-finite fields")
    return (values, distal) if include_distal else values


def openings(out, dt, cycles, holes):
    """Audit both RK stages against the flow at both ends of the only FL."""
    cols = ("step", "stage", "cycle", "id", "delta_head_Pa", "Q_TF_m3_s", "loss_W",
            "volume_TF_m3", "forward_m3", "reverse_m3")
    with (out / "node_tears.csv").open(encoding="utf-8") as f:
        header = next(csv.reader(f))
        links = np.loadtxt(f, delimiter=",", usecols=[header.index(k) for k in cols],
                           dtype=[(k, "U8" if k == "id" else "f8") for k in cols])
    if len(links) != 4*len(dt):
        raise ValueError("missing opening stages")
    with (out / "branches.csv").open(encoding="utf-8") as f:
        branches = {(int(r["cycle"]), r["end"]): float(r["net_from_node_m3"])
                    for r in csv.DictReader(f) if r["vessel"] == "F"}
    weights = .5*np.repeat(dt, 2)
    result = {}
    for name, end in (("entry", "sn"), ("exit", "tn")):
        part = links[links["id"] == name]
        if (not np.array_equal(part["step"], np.repeat(np.arange(1, len(dt)+1), 2))
                or not np.array_equal(part["stage"], np.tile([0., 1.], len(dt)))):
            raise ValueError("wrong opening layout")
        q = part["Q_TF_m3_s"]
        vol = q*weights
        forward, reverse = vol.clip(min=0.), (-vol).clip(min=0.)
        hole = next(h for h in holes if h["id"] == name)
        inertia = hole.get("inertance", 0.)
        head = part["delta_head_Pa"]
        drag = (hole["R"]+.5*RHO*np.abs(q)/(hole["area"]*hole["Cd"])**2)*q
        if not inertia and not np.allclose(drag, head, rtol=0., atol=2.1e-9):
            raise ValueError("algebraic opening head error")
        power = (drag if inertia else head)*q
        if (not np.allclose(vol, part["volume_TF_m3"], rtol=3.e-15, atol=0.)
                or not np.allclose(power, part["loss_W"], rtol=3.e-15, atol=0.)
                or not np.allclose(np.cumsum(forward), part["forward_m3"], rtol=1.e-12, atol=1.e-20)
                or not np.allclose(np.cumsum(reverse), part["reverse_m3"], rtol=1.e-12, atol=1.e-20)
                or power.min() < -1.e-12):
            raise ValueError("wrong opening volume or power")
        errors = [abs(float(vol[part["cycle"] == j].sum())-branches[j, end])
                  for j in range(1, cycles+1)]
        if max(errors) > 2.1e-17:
            raise ValueError("opening and branch volumes disagree")
        last = part["cycle"] == cycles
        dissipated = (power[last]*weights[last]).sum()
        if inertia:
            if q[0] != 0. or not np.array_equal(q[1:-1:2], q[2::2]):
                raise ValueError("lost opening state")
            q0, q1 = q[::2], q[1::2]
            change = .5*inertia*(q1-q0)*(q1+q0)
            dv = .5*dt*(q0+q1)
            work = dv*.5*(head[::2]+head[1::2])
            loss = dv*.5*(drag[::2]+drag[1::2])
            impulse = dt*((head-drag).reshape(-1, 2).mean(axis=1))
            if (not np.allclose(inertia*(q1-q0), impulse, rtol=0., atol=1.1e-9*dt+5.e-15)
                    or not np.allclose(work, change+loss, rtol=0., atol=1.e-15)
                    or loss.min() < -1.e-18):
                raise ValueError("inertial opening work or impulse error")
            dissipated = loss[last[::2]].sum()
        result[name] = dict(net_ml=float(vol[last].sum()*1.e6),
                            forward_ml=float(forward[last].sum()*1.e6),
                            reverse_ml=float(reverse[last].sum()*1.e6),
                            loss_mJ=float(dissipated*1.e3),
                            branch_error_m3=max(errors))
    return result


def balance(out, inflow, holes, cycles=CYCLES):
    # Independent signed integral of the piecewise-linear input. Knot
    # clipping makes the trapezoid exact over each full cycle.
    def columns(file, keys):
        with (out / (file+".csv")).open(encoding="utf-8") as f:
            header = next(csv.reader(f))
            return np.loadtxt(f, delimiter=",", usecols=[header.index(k) for k in keys]).T

    t, dt, mass, lumen, flux, head, power = columns("balance", (
        "time_s", "dt_s", "system_defect_m3", "max_lumen_defect_m3", "max_node_defect_m3_s",
        "max_head_defect_Pa", "max_power_defect_W"))
    beat, net = columns("node_boundaries", ("cycle", "volume_in_m3"))
    if t[-1] != cycles or len(net) != 2*len(t) or not np.all(np.diff(t) > 0.):
        raise ValueError("incomplete balance history")
    if not np.array_equal(dt, np.diff(t, prepend=0.)):
        raise ValueError("step durations disagree with accepted timestamps")
    input_error = max(abs(float(net[beat == i].sum())-inflow.mean()*1.e-6)
                      for i in range(1, cycles+1))
    peaks = [float(np.abs(x).max()) for x in (mass, lumen, flux, head, power, input_error)]
    if not np.all(np.array(peaks) < [1.e-15, 1.e-15, 2.1e-17, 2.1e-9, 1.e-12, 1.e-17]):
        raise ValueError(f"unbalanced simulation {peaks}")
    return dict(steps=len(t), mass_m3=peaks[0], lumen_m3=peaks[1], node_m3_s=peaks[2],
                head_Pa=peaks[3], power_W=peaks[4], input_error_m3=peaks[5]), openings(out, dt, cycles, holes)


def rms(v):
    return float(np.sqrt(np.mean(np.square(v))))


def error_components(error):
    """Partition the unshifted mean-square error by temporal and spatial means."""
    station_bias = error.mean(axis=1)
    offset = station_bias.mean()
    spatial = station_bias-offset
    pulsatile = error-station_bias[:, None]
    return dict(station_bias_mmHg=station_bias.tolist(), spatial_rms_mmHg=rms(spatial),
                pulsatile_rms_mmHg=rms(pulsatile), global_bias_mmHg=float(offset))


def metrics(values, pressure, flow, label):
    p, q, area = values[:, 1]
    reference = data.pressures(pressure)
    delta, target = p[0]-p[1], reference[0]-reference[1]
    signals = {}
    for n in (20, 40):
        measured = np.array([flow[label, side, n][1:6] for side in "TF"])
        sampled = q[:, :, ::SAMPLES//n]
        error = sampled-measured
        signals[n] = dict(rmse_ml_s=rms(error), tl_rmse_ml_s=rms(error[0]), fl_rmse_ml_s=rms(error[1]),
                          net_error_pp=data.share(sampled)-data.share(measured))
    return dict(fl_net_percent=data.share(q), peak_delta=data.signed_peak(delta),
                delta=data.range_and_sign(delta),
                p_rmse_mmHg=rms(p-reference), delta_rmse_mmHg=rms(delta-target),
                mean_delta_mmHg=float(delta.mean()), delta_bias_mmHg=float((delta-target).mean()),
                delta_error_components=error_components(delta-target),
                sign_agreement=float(np.mean(delta*target > 0.)),
                flow=signals, delta_site_rmse_mmHg=[rms(z) for z in delta-target],
                min_area_mm2=float(area.min()),
                drift_mmHg=rms(p-values[0, 0]), drift_ml_s=rms(q-values[1, 0]),
                station_net_ml=[float(v) for v in q.sum(axis=0).mean(axis=1)])


def run(exe, label, frames, cells, pressure, flow, **changes):
    # Only the two boundary channels are passed to model().
    inflow = flow[label, "T", frames][0]
    cfg = model(label, inflow, pressure[label]["outlet"], cells, **changes)
    raw = json.dumps(cfg, sort_keys=True, allow_nan=False).encode("utf-8")
    with tempfile.TemporaryDirectory(prefix="tbadflow-") as tmp:
        case = Path(tmp) / "input.yaml"
        case.write_bytes(raw)
        proc = subprocess.run([exe, "-i", case], cwd=tmp, text=True, capture_output=True, timeout=600)
        if proc.returncode:
            raise RuntimeError(proc.stdout+proc.stderr)
        out = Path(tmp) / "output"
        cycles = cfg["solver"]["cycles"]
        audit, tears = balance(out, inflow, cfg["dissection"]["nodeTears"], cycles)
        vals = interpolate(out / "fields.csv", cells, changes.get("offset", 0.), cycles)
    result = metrics(vals, pressure[label], flow, label)
    result["max_station_deviation_ml"] = max(abs(v-inflow.mean()) for v in result["station_net_ml"])
    if "wall_kernels" in changes:
        encoded = json.dumps(changes.pop("wall_kernels"), sort_keys=True, allow_nan=False).encode("utf-8")
        changes["kernel_sha256"] = data.sha256(encoded).hexdigest()
    result.update(label=label, frames=frames, cells=cells, controls=changes, audit=audit, openings=tears,
                  input_sha256=data.sha256(raw).hexdigest())
    print(label, frames, cells, changes, "FL %.3f, peak %.3f, RMSE dP %.3f, drift Q %.4g" %
          (result["fl_net_percent"], result["peak_delta"]["mmHg"], result["delta_rmse_mmHg"],
           result["drift_ml_s"]), flush=True)
    return result, vals[:, 1]


def distance(a, b):
    dp, dq, da = a-b
    return dict(p_mmHg=rms(dp), delta_mmHg=rms(dp[0]-dp[1]), q_ml_s=rms(dq),
                a_mm2=rms(da), fl_change_pp=abs(data.share(a[1])-data.share(b[1])))


def study(exe, pressure, flow, full):
    report = dict(article=data.DOI, dataset=data.DATA, source_audit=data.audit(pressure, flow),
                  source_sha256=dict(paper=data.PAPER_SHA, pressure=data.PRESSURE_SHA),
                  scope="Conditional descending-aorta simulation. No fitted time shift or parameter "
                        "optimization. Numerical agreement is distinct from experimental agreement.",
                  grids=[], sensitivity=[])
    for label in data.LABELS:
        for frames in (20, 40):
            previous = None
            for n in ((18, 36, 72) if full else (18,)):
                result, values = run(exe, label, frames, n, pressure, flow)
                if previous is not None:
                    result["change_from_previous_grid"] = distance(previous, values)
                previous = values
                report["grids"].append(result)
    if full:
        for label in data.LABELS:
            for change in (dict(offset=-.010), dict(offset=.010), dict(cfl=.21),
                           dict(support=0.), dict(gamma=2.), dict(cd=.7), dict(flap=4.e-9),
                           dict(wall_friction="zielke", cycles=12), dict(inertial=True)):
                result, _ = run(exe, label, 20, 36, pressure, flow, **change)
                report["sensitivity"].append(result)
    # These tolerances concern integration and grid resolution only. They
    # neither fit the parameters nor set thresholds for experimental agreement.
    checks = [row["drift_mmHg"] < .01 and row["drift_ml_s"] < .02
              for row in report["grids"]+report["sensitivity"]]
    for row in report["grids"]:
        if row["cells"] == 72:
            d = row["change_from_previous_grid"]
            checks.append(d["p_mmHg"] < .2 and d["delta_mmHg"] < .2
                          and d["q_ml_s"] < .35 and d["fl_change_pp"] < .05)
    report["numerical_checks"] = all(checks)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("pressure", type=Path, help="Stanford cathPressure.zip, repository version 4")
    parser.add_argument("paper", type=Path, help="PMC10728172.1.pdf")
    parser.add_argument("--full", action="store_true", help="grid refinement and sensitivity analysis")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    output = study(args.executable.resolve(), data.read_pressure(args.pressure),
                   data.read_flow(args.paper), args.full)
    args.out.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    raise SystemExit(0 if output["numerical_checks"] else 1)
