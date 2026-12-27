"""End-to-end checks with the installed CLI interface. Only the Python standard library is needed."""
from copy import deepcopy
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

EXE = Path(sys.argv[1]).resolve()
SAMPLE = Path(__file__).resolve().parents[1] / "input/dissection/paired.yaml"


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def run(case, error=None, *, energy=False):
    with TemporaryDirectory(prefix="eon-pair-") as folder:
        root = Path(folder)
        file = root / "case.yaml"
        file.write_text(case if isinstance(case, str) else json.dumps(case), encoding="utf-8")
        proc = subprocess.run([EXE, "-i", file.name], cwd=root, capture_output=True,
                              text=True, timeout=90)
        dst = root / "results-dissection"
        if error is not None:
            require(proc.returncode != 0 and error in proc.stderr, (error, proc.stderr))
            require(not dst.exists(), "invalid model wrote output")
            return
        require(proc.returncode == 0, proc.stderr)

        def load(name):
            with (dst / (name + ".csv")).open(encoding="utf-8") as f:
                data = [{k: (v if k == "id" else float(v)) for k, v in row.items()}
                        for row in csv.DictReader(f)]
            require(all(math.isfinite(v) for row in data for k, v in row.items()
                        if k != "id"), "non-finite " + name)
            return data

        result = load("paired"), load("balance"), load("tears")
        if energy:
            return (*result, load("energy"))
        return result


def sample():
    snapshots, balance, openings = run(SAMPLE.read_text(encoding="utf-8"))
    require(len(openings) == 2 * len(balance) and snapshots[-1]["time_s"] == .8, "missing results")
    initial = [2.1e-4 * .24, 1.4e-4 * .24]
    flux = [0., 0.]
    prev = 0.
    peak = 0.
    dp_seen = {name: set() for name in ("proximal", "distal")}
    for step, row in enumerate(balance, 1):
        require(row["step"] == step and row["time_s"]-prev == row["dt_s"],
                "step or clock mismatch")
        prev = row["time_s"]
        require(row["FL_in_m3"] == row["FL_out_m3"] == 0., "blind ends")
        exchange = 0.
        for i, (name, cell, resistance, area) in enumerate(
                [("proximal", 5, 8.e6, 2.5e-5), ("distal", 54, 1.1e7, 1.8e-5)]):
            tear = openings[2*(step-1)+i]
            require(tear["id"] == name and tear["cell"] == cell and tear["step"] == step,
                    "tear identity")
            q = tear["Q_TF_m3_s"]
            expected = resistance*q + .5*1060.*q*abs(q)/(.76*area)**2
            require(abs(expected - tear["delta_p_Pa"]) < 1.e-9, "bidirectional loss")
            if abs(q) > 1.e-9:
                dp_seen[name].add(1 if q > 0 else -1)
            exchange += tear["step_TF_m3"]
        require(abs(exchange - row["TL_to_FL_m3"]) < 1.e-20, "tear ledger")
        flux[0] += row["TL_in_m3"]-row["TL_out_m3"]-exchange
        flux[1] += exchange
        for j, tag in enumerate(("TL", "FL")):
            residual = row[tag+"_m3"]-initial[j]-flux[j]
            peak = max(peak, abs(residual))
            require(abs(residual-row[tag+"_defect_m3"]) < 1.e-17, "defect ledger")
    require(peak < 2.e-16 and all(v == {-1, 1} for v in dp_seen.values()), "exchange or mass")
    require(abs(sum(r["forward_m3"]-r["reverse_m3"] for r in openings[-2:])-flux[1]) < 1.e-17,
            "forward and reverse tear volumes")
    require(len(snapshots) % 60 == 0, "missing paired profile")
    for index, row in enumerate(snapshots):
        j = index % 60
        require(row["cell"] == j and abs(row["x_m"] - (j+.5)*.004) < 1.e-15, "paired coordinates")
        gap = row["p_T_Pa"]-row["p_F_Pa"]
        shift = gap / (.6*70000/(2*2.1e-4)+.6*55000/(2*1.4e-4))
        require(abs(shift-row["flap_area_m2"]) < 1.e-16, "Mynard-style septal compliance")
        for tag, a0, beta, sign in [("T", 2.1e-4, 70000., 1), ("F", 1.4e-4, 55000., -1)]:
            expected = a0*(1.+(row["p_"+tag+"_Pa"]-8000.)/beta)**2 + sign*shift
            require(abs(row["A_"+tag+"_m2"]-expected) < 1.e-16, "free-wall reconstruction")
    print("sample steps", len(balance), "maximum reconstructed volume residual (m3)", peak)


def small():
    faces = [0., .008, .022, .033, .042, .048, .054, .065, .08]
    common = dict(L=.08, M=8, xLists=faces, Pd=8000., inlet="wall", outlet="wall")
    return dict(solver=dict(scheme="dissection", Period=.04, cycles=1, Ccfl=.4, OUTPUTNSTEP=1),
                blood=dict(rho=1060., mu=.0035),
                dissection=dict(trueLumen="TL", falseLumen="FL", flapCompliance=4.e-9),
                network=[dict(common, label="FL", sn=3, tn=4, R0=.006, E=500000., hR=.1),
                         dict(common, label="TL", sn=1, tn=2, A0=.00021, beta=70000.)])


def mechanics():
    model = small()
    model["network"][1]["inlet"] = dict(type="pressure",
        value=[[0., 8000.], [.01, 8300.], [.02, 8000.], [.04, 8000.]])
    model["network"][1]["outlet"] = dict(type="pressure", value=8000.)
    for compliance in [0., 4.e-9]:
        model["dissection"]["flapCompliance"] = compliance
        profile, ledger, openings = run(model)
        require(not openings and all(row["TL_to_FL_m3"] == 0 for row in ledger), "intact flap leakage")
        change = max(abs(row["FL_m3"]-ledger[0]["FL_m3"]) for row in ledger)
        peak = max(abs(row["p_F_Pa"]-8000.) for row in profile)
        require(change < 1.e-17 and (peak > 5. if compliance else peak < 1.e-8), "passive coupling")
        require(max(abs(r["Q_F_m3_s"]) for r in profile) > 1.e-8 if compliance else
                all(abs(r["Q_F_m3_s"]) < 1.e-17 for r in profile), "blind lumen pressure wave")
        print("compliance", compliance, "false-lumen peak pressure change (Pa)", peak,
              "max volume change (m3)", change)
    model["network"].reverse()
    reordered, _, _ = run(model)
    require(reordered == profile, "order-dependent lumen mapping")
    for v in model["network"]:
        v["gamma_profile"] = [9.]*8
    require(run(model)[0] == profile, "constant per-cell friction changed the solution")


def stored_energy():
    # Integrate each free-wall law from its reference state. Unequal
    # reference pressures also exercise the signed septal displacement.
    cfg = small()
    f, t = cfg["network"]
    for key in ("R0", "E", "hR"):
        del f[key]
    f.update(A0=.00014, beta=55000., Pd=8100., Pinit=8130.)
    t["inlet"] = dict(type="pressure",
                      value=[[0., 8000.], [.01, 8760.], [.024, 7430.], [.04, 8000.]])
    t["outlet"] = dict(type="pressure", value=8000.)
    cfg["solver"].update(energy_audit=True, wall_friction="zielke")
    for wall in ("sqrt", "linear"):
        cfg["dissection"]["wall"] = wall
        profile, ledger, _, energy = run(cfg, energy=True)
        require(len(energy) == len(ledger), "missing energy steps")
        require(len(profile) == 8*(len(ledger)+1), "missing accepted fields")
        previous = None
        for j in range(len(ledger)+1):
            kinetic = elastic = flap = 0.
            for r in profile[8*j:8*(j+1)]:
                dx = r["x_right_m"]-r["x_left_m"]
                gap = r["p_T_Pa"]-r["p_F_Pa"]
                flap += dx*.5*cfg["dissection"]["flapCompliance"]*gap*gap
                for name, vessel in (("T", t), ("F", f)):
                    p = r["p_"+name+"_Pa"]
                    q = r["Q_"+name+"_m3_s"]
                    a = r["A_"+name+"_m2"]
                    z = (p-vessel["Pd"])/vessel["beta"]
                    delta = 2.*z+(z*z if wall == "sqrt" else 0.)
                    strain = z*z+(2./3.*z**3 if wall == "sqrt" else 0.)
                    elastic += dx*vessel["A0"]*(vessel["Pd"]*delta+vessel["beta"]*strain)
                    kinetic += dx*.5*cfg["blood"]["rho"]*q*q/a
            if previous is not None:
                e = energy[j-1]
                for key, x, old in zip(("kinetic", "free_wall", "flap"), (kinetic, elastic, flap), previous):
                    require(abs(x-old-e[key+"_delta_J"]) < 1.e-15, "energy change "+key)
                require(e["friction_loss_J"] >= 0., "negative wall loss")
                require(e["time_s"] == ledger[j-1]["time_s"], "inconsistent energy clock")
            previous = kinetic, elastic, flap
        require(max(abs(e["memory_delta_J"]) for e in energy) > 1.e-10, "missing modal storage")


def tapered():
    cfg = small()
    cfg["dissection"]["flapCompliance"] = [1.e-9*(1+j) for j in range(8)]
    for i, vessel in enumerate(cfg["network"]):
        for key in ("M", "L", "A0", "R0", "hR", "beta"):
            vessel.pop(key, None)
        vessel.update(RLists=[.006+.0001*j for j in range(9)],
                      hLists=[.001-.00001*j for j in range(9)],
                      E=5.e5, Pinit=8300.+300.*i)
    profile, _, _ = run(cfg)
    for row in profile:
        j = int(row["cell"])
        r = .006+.0001*(j+.5)
        beta = 5.e5*(.001-.00001*(j+.5))/(.75*r)
        for tag, dp, sign in [("F", 300., -1.), ("T", 600., 1.)]:
            area = math.pi*r*r*(1.+dp/beta)**2 + sign*300.e-9*(1+j)
            require(abs(row["A_"+tag+"_m2"]-area) < 1.e-17, "node-to-center geometry")
            require(abs(row["Q_"+tag+"_m3_s"]) < 1.e-16, "taper equilibrium")


def step_limits():
    # No implicit legacy fixed step, including sub-10 microsecond periods.
    cfg = small()
    cfg["solver"].update(Period=1.e-6, cycles=2, outputCycles=1, OUTPUTNSTEP=100)
    cfg["network"][0].update(sn=101, tn=202)
    profiles, ledger, _ = run(cfg)
    require([r["time_s"] for r in ledger] == [1.e-6, 2.e-6], "adaptive short periods")
    require({r["time_s"] for r in profiles} == {0., 2.e-6}, "paired output cycles")
    cfg["solver"]["dt"] = .05
    require(run(cfg)[1] == ledger, "a nonbinding dt cap changed the solution")
    cfg["solver"].pop("dt")
    cfg["solver"]["nsteps"] = 4
    _, ledger, _ = run(cfg)
    require(len(ledger) >= 8 and ledger[-1]["time_s"] == 2.e-6 and
            all(0. < r["dt_s"] <= 2.5e-7 for r in ledger), "paired nsteps bound")


def phase_output():
    cfg = small()
    cfg["solver"].update(cycles=3, outputSamples=7, outputCycles=1, Period=.031)
    run(cfg, "choose outputSamples")
    cfg["solver"].pop("OUTPUTNSTEP")
    cfg["network"][1]["inlet"] = dict(
        type="flow", value=[[0., 0.], [.009, 1.e-6], [.015, -1.e-6], [.031, 0.]])
    for n in (1, 7, 312):
        cfg["solver"]["outputSamples"] = n
        field, ledger, _ = run(cfg)
        expected = [0.]+[c*.031+.031*(j/n) if j < n else (c+1)*.031
                         for c in (1, 2) for j in range(1, n+1)]
        require([r["time_s"] for r in field[::8]] == expected, "paired sample grid")
        require(set(expected[1:]) <= {r["time_s"] for r in ledger}, "interpolated snapshots")
    cfg["solver"].update(outputSamples=0)
    run(cfg, "outputSamples must be positive")


def rejects():
    cfg = small()
    cfg["solver"]["wall_friction"] = "zielke"
    cfg["blood"]["mu"] = 0.
    run(cfg, "positive viscosity")
    for update, message in [
        (dict(wall_friction="womersley"), "quasi_steady or zielke"),
        (dict(dt=-.01), "invalid dt"),
        (dict(nsteps=0), "nsteps must be positive"),
        (dict(nsteps=100, dt=.01), "choose dt or nsteps"),
    ]:
        cfg = small()
        cfg["solver"].update(update)
        run(cfg, message)
    for update, error in [
        ({"xLists": [0., .008, .021, .033, .042, .048, .054, .065, .08]}, "at face 2"),
        ({"xLists": [0., .008, .022, .033, .042, .048, .044, .065, .08]}, "at face 6"),
        ({"L": .09}, "L conflicts"),
        ({"tn": 3}, "distinct"),
        ({"tn": 0}, "positive"),
        ({"M": 7}, "M conflicts"),
        ({"gamma_profile": [2., 3.]}, "one value per paired cell"),
        ({"gamma_profile": [2.]*7+[0.]}, "invalid gamma_profile"),
        ({"beta": -1.}, "invalid lumen material"),
    ]:
        model = small()
        model["network"][1].update(update)
        run(model, error)
    model = small()
    for bad, error in [
        (dict(trueLumen="missing"), "label"),
        (dict(kappa=[1., 1.]), "exactly one"),
        (dict(flapCompliance=-1.), "compliance"),
        (dict(tears=[dict(id="tear", cell=8, R=1.e7)]), "paired cell"),
    ]:
        cfg = deepcopy(model)
        cfg["dissection"].update(bad)
        run(cfg, error)
    model["solver"].pop("scheme")
    run(model, "requires solver.scheme")


if __name__ == "__main__":
    sample()
    mechanics()
    stored_energy()
    tapered()
    step_limits()
    phase_output()
    rejects()
