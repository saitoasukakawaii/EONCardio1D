"""Compare native online balances with independent full-step field quadrature."""
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


BUDGET, MAIN = map(lambda name: str(Path(name).resolve()), sys.argv[1:])
RHO, MU, R, H, E, L, N = 1060., .0035, .005, .0005, 400000., .08, 10
PD, PE, LS, T = 9200., 800., .007, .06
AREA = math.pi*R**2
BETA = E*H/(.75*R)
DRAG = 2*math.pi*(9+2)*MU


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def close(x, y, atol=1e-13, rtol=1e-9):
    check(math.isfinite(x) and math.isclose(x, y, abs_tol=atol, rel_tol=rtol), (x, y, atol))


def case(grid, inertia=True):
    common = dict(R0=R, E=E, h0=H, L=L, M=N, Pext=PE, Pd=PD, Pinit=PE+PD,
                  gamma_profile=9., reconstruction="mc", wellBalancedArtery=True,
                  outputIndex=[(i+.5)/N for i in range(N)])
    return dict(blood=dict(rho=RHO, mu=MU, sigma=.5), outputDir="raw",
                write_results=["Pface", "Qface", "Aface", "A", "Q"],
                solver=dict(Period=T, Ccfl=.7, cycles=3, cycle_diagnostics=True, outputCycles=0,
                            output_cycle_end=True, OUTPUTNSTEP=1, output_precision="roundtrip", **grid),
                network=[dict(common, label="up", sn=1, tn=2, inlet="Q", inlet_sampling="mean",
                              stenosis=True, stenosis_inertia=inertia, Ls=LS,
                              **{"inlet file": "inlet.dat", "stenosis rate": .45}),
                         dict(common, label="down", sn=2, tn=3, outletType="reflection", RT=0.)])


def run(path, cfg, full=False, error=None):
    (path/"case.json").write_text(json.dumps(cfg))
    command = [MAIN, "-i", "case.json"] if full else [BUDGET, "case.json", "small"]
    result = subprocess.run(command, cwd=path, text=True, timeout=30, capture_output=True,
                            env=dict(os.environ, OMP_NUM_THREADS="2", OMP_DYNAMIC="FALSE"))
    check((result.returncode == 0) == (error is None), result.stdout+result.stderr)
    if error:
        check(error in result.stderr, result.stderr)
    check(not list(path.rglob(".artery-run-*")), "staged output leaked")


def read(path):
    with path.open() as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def state(a, q):
    # Direct antiderivative of the tube law. The C++ version factors the
    # polynomial in sqrt(A/A0); this version uses separate integral terms.
    u = [v/b for v, b in zip(q, a)]
    dx = L/N
    wall = [(PD+PE-BETA)*(b-AREA)+2*BETA/3*(b*math.sqrt(b/AREA)-AREA) for b in a]
    energy = dx*(sum(wall)+.5*RHO*sum(v*w for v, w in zip(q, u)))
    return (RHO*dx*sum(u), DRAG*dx*sum(w/b for w, b in zip(u, a)),
            DRAG*dx*sum(w*w for w in u), energy)


def trace(folder, label):
    matrix = {}
    for field in ("Pface", "Qface", "Aface", "A", "Q"):
        n = 2 if field.endswith("face") else N
        rows = [list(map(float, line.split())) for line in
                (folder/(label+"_"+field+".dat")).read_text().splitlines()]
        matrix[field] = [[x[2] for x in rows[i:i+n]] for i in range(0, len(rows), n)]
    data = []
    for p, q, a, area, flow in zip(*matrix.values()):
        heads = [s+.5*RHO*(v/b)**2 for s, v, b in zip(p, q, a)]
        data.append((q, heads, state(area, flow)))
    return data, [x[0] for x in rows[::N]]


def verify(path, grid, inertia=True):
    cfg = case(grid, inertia)
    run(path, cfg, True)
    run(path, cfg)
    raw, folder = path/"raw", path/"small"
    check((raw/"cycle_diagnostics.csv").read_bytes() == (folder/"cycle_diagnostics.csv").read_bytes(),
          "ordinary run and instrumented run disagree")
    network, vessels, stenoses = (read(folder/(s+".csv")) for s in ("network", "vessels", "stenoses"))
    check(len(network) == len(stenoses) == 3 and len(vessels) == 6, "cycle count")
    up, times = trace(raw, "up")
    down, _ = trace(raw, "down")
    check(len(times) == len(down) == sum(r["steps"] for r in network), "missing steps")
    dts = [a-b for a, b in zip(times, [0.]+times[:-1])]
    a = AREA*.55
    k1 = 8*math.pi*MU*(.83*LS+3.28*math.sqrt(a/math.pi))/a**2
    k2 = .76*RHO*(1/a-1/AREA)**2
    k3 = 1.2*RHO*LS/AREA if inertia else 0.
    i = 0
    flows = [u[0][1] for u in up]
    check(min(flows) < -1e-6 < 1e-6 < max(flows), "missing reverse flow")
    for c, (net, lesion) in enumerate(zip(network, stenoses)):
        j = i+int(net["steps"])
        close(sum(dts[i:j]), T)
        close(net["T_s"], T)
        close(net["cycle"], c+1)
        close(lesion["node"], 2)
        close(lesion["Q_start_m3_s"], flows[i-1] if i else 0.)
        close(lesion["Q_end_m3_s"], flows[j-1])
        visc = sep = be = work = 0.
        for k in range(i, j):
            q = flows[k]
            dq = q-(flows[k-1] if k else 0.)
            dh = up[k][1][1]-down[k][1][0]
            visc += k1*dts[k]*q*q
            sep += k2*dts[k]*abs(q)**3
            be += k3*dq*dq/2
            work += q*dh*dts[k]
        storage = k3/2*(flows[j-1]**2-(flows[i-1]**2 if i else 0.))
        for key, wanted in zip(("viscous_J", "separation_J", "storage_J", "backward_euler_J", "work_J"),
                               (visc, sep, storage, be, work)):
            close(lesion[key], wanted, 2e-16)
        close(lesion["residual_J"], 0., 1e-13)
        check(lesion["max_error_Pa"] < 1e-5 and net["max_flow_jump_m3_s"] < 1e-14, "node defect")
        check(be > 0. if inertia else be == 0., "unexpected inertial coefficient")
        close(net["stenoses_J"], work)
        residual = 0.
        for idx, data in enumerate((up, down)):
            v = vessels[2*c+idx]
            close(v["vessel"], idx)
            prev = start = data[i-1][2] if i else state([AREA]*N, [0.]*N)
            head = drag = absolute = power = losses = 0.
            for ((qi, qo), (hi, ho), s), dt in zip(data[i:j], dts[i:j]):
                force = .5*(prev[1]+s[1])
                head += dt*(hi-ho)
                drag += dt*force
                absolute += abs(dt*(hi-ho-force)+prev[0]-s[0])
                power += dt*(qi*hi-qo*ho)
                losses += dt*.5*(prev[2]+s[2])
                prev = s
            impulse = prev[0]-start[0]
            for key, value in zip(("head_drop_Pa", "acceleration_Pa", "drag_Pa",
                                   "momentum_residual_Pa", "momentum_L1_Pa"),
                                  (head, impulse, drag, head-impulse-drag, absolute)):
                close(v[key], value/T, 2e-9)
            for key, value in zip(("work_J", "E_start_J", "E_end_J", "friction_J",
                                   "energy_residual_J"),
                                  (power, start[3], prev[3], losses, power-prev[3]+start[3]-losses)):
                close(v[key], value, 3e-15)
            residual += v["energy_residual_J"]
        close(net["vessel_residual_J"], residual)
        close(net["energy_residual_J"], residual+lesion["residual_J"])
        i = j
    keep = (folder/"vessels.csv").read_bytes()
    run(path, cfg, error="new output directory")
    check((folder/"vessels.csv").read_bytes() == keep, "existing output changed")


def diamond(path, rest=False):
    cfg = case({"nsteps": 384})
    up, down = cfg["network"]
    for key in ("stenosis", "stenosis_inertia", "Ls", "stenosis rate"):
        del up[key]
    down.update(sn=3, tn=4)
    arms = []
    for i in range(2):
        arm = dict(down, label="arm"+str(i), sn=2, tn=3, L=.055+.02*i,
                   Rp=.004, Rd=.0033+.0002*i, radiusType="linear_area")
        for key in ("outletType", "RT", "R0"):
            del arm[key]
        arms.append(arm)
    cfg["network"] += arms
    if rest:
        # RT=0 means zero incoming invariant around zero transmural
        # pressure. A sealed end is at rest for any uniform gauge pressure.
        down["RT"] = 1.
        (path/"inlet.dat").write_text("0 0\n0.06 0\n")
    run(path, cfg)
    folder = path/"small"
    check(not read(folder/"stenoses.csv"), "unexpected lesion")
    for s in read(folder/"network.csv"):
        check(s["max_flow_jump_m3_s"] < 1e-14 and s["max_head_spread_Pa"] < 1e-5, "junction jump")
        close(s["energy_residual_J"], s["vessel_residual_J"]+s["junctions_J"], 1e-14)
        if rest:
            close(s["friction_J"], 0., 1e-22)
            close(s["energy_residual_J"], 0., 1e-15)
        else:
            check(s["friction_J"] > 0., "missing drag")
    if rest:
        for v in read(folder/"vessels.csv"):
            close(v["momentum_L1_Pa"], 0., 1e-7)


def equilibria(path):
    # Four boundary controls at the same uniform pressure. A matched
    # load with a nonzero pressure datum must not release the initial strain.
    for control, value in (("Q", 0.), ("P", PD+PE), ("A", AREA), ("u", 0.)):
        folder = path/control
        folder.mkdir()
        cfg = case({"dt": .0003})
        up, down = cfg["network"]
        up["inlet"] = control
        del up["inlet_sampling"]
        down.update(outletType="resistance", R1=2.e8, Pout=PD+PE)
        del down["RT"]
        (folder/"inlet.dat").write_text(f"0 {value}\n")
        run(folder, cfg)
        for s in read(folder/"small/network.csv"):
            close(s["friction_J"], 0., 1e-22)
            close(s["energy_residual_J"], 0., 1e-14)
        if control == "Q":
            # The default reflection datum is zero transmural pressure.
            up.update(Pd=0., Pinit=PE)
            down.update(Pd=0., Pinit=PE, outletType="reflection", RT=0.)
            del down["R1"], down["Pout"]
            (folder/"small").rename(folder/"load")
            run(folder, cfg)
            for r in read(folder/"small/vessels.csv"):
                close(r["momentum_L1_Pa"], 0., 1e-7)


def refinement(path):
    cfg = case({"nsteps": 200})
    cfg["solver"].update(cycles=2)
    old = None
    for scale in (1, 2, 4):
        folder = path/str(scale)
        folder.mkdir()
        (folder/"inlet.dat").write_bytes((path/"inlet.dat").read_bytes())
        cfg["solver"]["nsteps"] = scale*200
        for v in cfg["network"]:
            v.update(M=scale*N)
        run(folder, cfg)
        now = (sum(r["momentum_L1_Pa"] for r in read(folder/"small/vessels.csv")),
               sum(abs(r["energy_residual_J"]) for r in read(folder/"small/vessels.csv")),
               sum(r["backward_euler_J"] for r in read(folder/"small/stenoses.csv")))
        if old:
            check(all(new < .85*prev for new, prev in zip(now, old)), (now, old))
        old = now


def main():
    with TemporaryDirectory() as d:
        for name, grid in [("fixed", {"nsteps": 256}), ("dt", {"dt": T/256.25}), ("adaptive", {})]:
            path = Path(d)/name
            path.mkdir()
            (path/"inlet.dat").write_text("0 0\n0.012 1.4e-5\n0.029 0\n0.043 -7.0e-6\n0.06 0\n")
            verify(path, grid, name != "dt")
        equilibria(path)
        refinement(path)
        for rest in (True, False):
            sample = Path(d)/("rest" if rest else "diamond")
            sample.mkdir()
            (sample/"inlet.dat").write_bytes((path/"inlet.dat").read_bytes())
            diamond(sample, rest)
        cfg = case({"nsteps": 128})
        cfg["network"][0]["sn"] = 0
        run(path, cfg, error="Invalid node ID")
        cfg = case({"nsteps": 128, "dt": .0001})
        run(path, cfg, error="conflicting step settings")
        cfg = case({"scheme": "dissection"})
        run(path, cfg, error="ordinary legacy")
        cfg = case({"nsteps": 1})
        (path/"small").rename(path/"used")
        run(path, cfg, error="violates CFL")
        check(not list((path/"small").glob("*.csv")), "published a failed run")


if __name__ == "__main__":
    main()
