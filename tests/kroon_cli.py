"""Independent checks of the fully assembled Kroon equations, standard library only."""
import copy
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def vessel(name, sn, tn, length, rp, rd, cells=2, load=None):
    v = dict(label=name, sn=sn, tn=tn, L=length, Rp=rp, Rd=rd, h0=.0004,
             E=500000., M=cells)
    if load:
        v["wk3"] = dict(zip(("Z", "R", "C"), load))
    return v


def model():
    return dict(outputDir="output", blood=dict(rho=1020., mu=.004, sigma=.45),
                solver=dict(scheme="kroon", Period=.016, steps_per_cycle=32,
                            max_cycles=1, cycle_tolerance=0., write_interior=True),
                kroon=dict(initial_pressure=11000., venous_pressure=10800.,
                           inlet_node=6, p0=12200., p1=2900., p2=3800., beta1=.42,
                           beta2=4.8, inflow=[[0, 0], [.25, 8e-6], [.75, -1.4e-6], [1, 0]]),
                network=[
                    vessel("in", 6, 11, .033, .0045, .0041, 3),
                    vessel("a", 11, 25, .023, .0035, .0031),
                    vessel("b", 11, 9, .026, .0034, .003),
                    vessel("cross", 25, 9, .014, .0019, .002, 1),
                    vessel("l", 25, 35, .052, .0028, .0022, 3, (5e8, 2e9, 2e-10)),
                    vessel("r", 9, 17, .034, .0026, .0024, 2, (6e8, 1.9e9, 3e-10))])


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def material(v, j, pressure, config):
    # SI form evaluated directly from Eqs. 3–5 at the previous level.
    m, b = config["kroon"], config["blood"]
    r = v["Rp"] + j*(v["Rd"]-v["Rp"])/v["M"]
    a0 = math.pi*r*r
    ca = 2*math.pi*(1-b["sigma"]**2)*r**3/(v["h0"]*v["E"])
    u = (pressure-m["p1"])/m["p2"]
    u0 = (m["p0"]-m["p1"])/m["p2"]
    a = a0+ca*(m["beta1"]*(pressure-m["p0"])+m["beta2"]*m["p2"]*(math.atan(u)-math.atan(u0)))
    compliance = ca*(m["beta1"]+m["beta2"]/(1+u*u))
    alpha = math.sqrt(2*a0*b["rho"]/(config["solver"]["Period"]*b["mu"]))
    z = max(0., 1-math.sqrt(2)/alpha)**2
    delta = 2*(1-z*(1-math.log(z)))/(1-z)**2 if z else 2.
    return a, compliance, z, delta


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def verify(where, config):
    network = config["network"]
    rows, caprows = read(where/"waveforms.csv"), read(where/"capacitors.csv")
    steps = config["solver"]["steps_per_cycle"]
    n = sum(v["M"]+1 for v in network)
    check(len(rows) == n*(steps+1) and len(caprows) == 2*(steps+1), "missing samples")
    p, q, a = ([[float(r[key]) for r in rows[i:i+n]] for i in range(0, len(rows), n)]
               for key in ("p_Pa", "q_m3_s", "area_m2"))
    pc = {(float(r["phase"]), r["label"]): float(r["pc_Pa"]) for r in caprows}
    rho, mu = config["blood"]["rho"], config["blood"]["mu"]
    dt = config["solver"]["Period"]/steps
    pressure_mass = config["solver"]["mass"] == "pressure"
    implicit = config["solver"].get("momentum") == "implicit"

    for j in range(1, steps+1):
        def bdf(value):
            return (3*value(j)-4*value(j-1)+value(max(0, j-2)))/(2*dt)
        phase = j/steps
        profile = config["kroon"]["inflow"]
        prescribed = next(y+(phase-x)*(b-y)/(t-x) for (x, y), (t, b)
                          in zip(profile, profile[1:]) if x <= phase <= t)
        balances = {config["kroon"]["inlet_node"]: -prescribed}
        pressure = {}
        first = 0
        for v in network:
            last = first+v["M"]
            dx = v["L"]/v["M"]
            for node, k, sign in ((v["sn"], first, 1), (v["tn"], last, -1)):
                check(p[j][k] == pressure.setdefault(node, p[j][k]), "junction pressure")
                balances[node] = balances.get(node, 0.)+sign*q[j][k]
            if "wk3" in v:
                z, r, c = (v["wk3"][key] for key in ("Z", "R", "C"))
                def cap(k):
                    return pc[(k/steps, v["label"])]
                check(abs((p[j][last]-cap(j))/z-q[j][last]) < 1e-17, "WK3 series")
                distal = (cap(j)-config["kroon"]["venous_pressure"])/r
                check(abs(c*bdf(cap)+distal-q[j][last]) < 1e-17, "WK3 storage")
                balances[v["tn"]] += distal+c*bdf(cap)
            for i in range(first, last):
                points = (i, i+1)
                for k in points:
                    row = rows[n*j+k]
                    check(int(row["station"]) == k and row["label"] == v["label"]
                          and float(row["phase"]) == phase, "wrong station order")
                    check(abs(float(row["x_m"])-(k-first)*dx) < 1e-15, "coordinate")
                    exact = material(v, k-first, p[j][k], config)[0]
                    check(abs(a[j][k]/exact-1) < 1e-13, "wrong wall result")
                level = j if implicit else j-1
                prop = [material(v, k-first, p[level][k], config) for k in points]
                flux = [delta*q[level][k]**2/area for k, (area, _, _, delta) in zip(points, prop)]
                grad = (p[level][i+1]-p[level][i])/dx
                mass = q[j][i+1]-q[j][i]
                momentum = p[j][i+1]-p[j][i]
                for k, (area, compliance, zeta, _) in zip(points, prop):
                    r = math.sqrt(area/math.pi)
                    tau = -2*mu*q[level][k]/((1-zeta)*r*area) + r*(1-zeta)*grad/4
                    storage = (compliance*bdf(lambda t: p[t][k]) if pressure_mass
                               else bdf(lambda t: a[t][k]))
                    mass += dx/2*storage
                    momentum += dx/2*(rho/area*(bdf(lambda t: q[t][k])
                                                 +(flux[1]-flux[0])/dx)-2*tau/r)
                check(abs(mass) < 2e-16, f"element mass residual {mass}")
                check(abs(momentum) < 2e-9, f"momentum residual {momentum}")
            first = last+1
        check(max(map(abs, balances.values())) < 1e-17, "junction mass")
    metrics = read(where/"cycles.csv")[0]
    defect = abs(float(metrics["inventory_integral_m3"]))
    check(defect > 1e-14 if pressure_mass else defect < 1e-17, f"inventory {defect}")


def main(binary):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        where = folder/"output"
        def run(config, failure=None):
            (folder/"input.json").write_text(json.dumps(config))
            result = subprocess.run([binary, "-i", "input.json"], cwd=folder, text=True,
                                    capture_output=True, timeout=20)
            details = result.stdout+result.stderr
            if failure is None:
                check(result.returncode == 0, details)
            else:
                check(result.returncode != 0 and failure in details, f"expected {failure} in {details}")
                check((where/"cycles.csv").read_bytes() == previous, "clobbered results")
                check(not list(where.glob(".artery-run-*")), "staging leak")
        good = model()
        for mode in ("pressure", "area"):
            good["solver"]["mass"] = mode
            run(good)
            verify(where, good)
        good["solver"]["momentum"] = "implicit"
        run(good)
        verify(where, good)
        previous = (where/"cycles.csv").read_bytes()
        for section, updates, message in [
                ("kroon", dict(inflow=[[0, 0], [1, 1]]), "equal endpoint"),
                ("kroon", dict(inflow=[[0, 0], [0, 1], [1, 0]]), "strictly increasing"),
                ("solver", dict(cycle_tolerance=.0001), "too few cycles"),
                ("solver", dict(max_cycles=2, cycle_tolerance=1e-14), "tolerance not reached"),
                ("solver", dict(flow_rms_floor=-1), "invalid flow_rms_floor"),
                ("solver", dict(pressure_rms_floor="bad"), "pressure_rms_floor"),
                ("solver", dict(mass="clip"), "mass must"),
                ("solver", dict(mass="pressure"), "requires area"),
                ("solver", dict(momentum="new"), "momentum must"),
                ("solver", dict(dt=.002), "unsupported key"),
                ("blood", dict(rho=0.), "invalid vessel"),
                ("kroon", dict(initial_pressure=-1e7), "positive-area branch"),
                ("kroon", dict(inlet_node=35), "misplaced"),
                ("network", dict(sn=999), "non-inlet leaf"),
                ("network", dict(M=-1), "Kroon"),
                ("network", dict(wk3=dict(Z=1, R=1, C=0)), "positive WK3"),
                ("network", dict(label="in"), "endpoints or label"),
                ("network", dict(h0=.00001, E=50000.), "positive-area branch")]:
            bad = copy.deepcopy(good)
            if section == "network":
                bad["network"][-1].update(updates)
            else:
                bad[section].update(updates)
            run(bad, message)
        bad = copy.deepcopy(good)
        bad["network"].extend([vessel("x", 50, 51, .04, .01, .01),
                               vessel("y", 51, 50, .04, .01, .01)])
        run(bad, "disconnected")
        # Parallel edges share pressure matrix slots even with reversed direction.
        parallel = copy.deepcopy(good)
        parallel["network"].append(vessel("return", 9, 25, .012, .0019, .002, 1))
        run(parallel)
        verify(where, parallel)

        # Identical daughter branches. At the bridge midpoint the signed
        # flow is antisymmetric and can be numerical noise at every phase.
        balanced = copy.deepcopy(good)
        v = balanced["network"]
        for i, j in ((2, 1), (5, 4)):
            v[i] = dict(v[j], label=v[i]["label"], sn=v[i]["sn"], tn=v[i]["tn"])
        v[3].update(M=2, Rd=v[3]["Rp"])
        balanced["solver"].update(Period=.25, steps_per_cycle=250, max_cycles=60,
                                  flow_rms_floor=1e-10, cycle_tolerance=.001)
        balanced["kroon"].update(venous_pressure=11000.,
                                 inflow=[[0, 0], [.25, 1e-7], [.75, -1e-7], [1, 0]])
        run(balanced)
        last = read(where/"cycles.csv")[-1]
        check(float(last["q_stop"]) < .001 and float(last["q_stop"]) <= float(last["q_rel_l2"]),
              "flow norm floor")
        layout = read(where/"stations.csv")
        mid = [s for s in layout if s["label"] == "cross"][1]["station"]
        values = [abs(float(row["q_m3_s"])) for row in read(where/"waveforms.csv")
                  if row["station"] == mid]
        check(len(values) == 251 and max(values) < 1e-16, "broken bridge symmetry")


if __name__ == "__main__":
    main(str(Path(sys.argv[1]).resolve()))
