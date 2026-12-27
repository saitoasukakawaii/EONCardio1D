"""Independent end-to-end audits of paired dissection junctions. Standard library only."""
from collections import defaultdict
from copy import deepcopy
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

EXE = Path(sys.argv[1]).resolve()
SAMPLE = Path(__file__).resolve().parents[1] / "input/dissection/branched.yaml"
TEXT = {"vessel", "partner", "TL", "FL", "id", "lumen", "end"}
RHO, BASE, PERIOD = 1060., 8000., .021
X = [0., .007, .017, .023, .032, .04, .047, .056, .065]
WK = dict(type="wk3", R1=3.e7, R2=4.e8, Cc=1.1e-10, Pout=BASE, PcInit=BASE+23.)
BC = dict(type="resistance", R=3.e8, value=BASE)


def require(ok, what):
    if not ok:
        raise AssertionError(what)


def near(a, b, tol, what):
    require(abs(a-b) <= tol, (what, a, b, tol))


def run(cfg, error=None, wave=None, check_overwrite=False, sample_dir="results-paired-tree"):
    with TemporaryDirectory(prefix="eon-branch-") as folder:
        root = Path(folder)
        inp = root / "input"
        inp.mkdir()
        case = inp / "case.yaml"
        sample = isinstance(cfg, str)
        case.write_text(cfg if sample else json.dumps(cfg), encoding="utf-8")
        if wave is not None:
            (inp / "inlet.txt").write_text(wave, encoding="utf-8")
        out = root / (sample_dir if sample else cfg["outputDir"])

        def execute():
            return subprocess.run([EXE, "-i", str(case)], cwd=root, text=True,
                                  capture_output=True, timeout=90)
        proc = execute()
        if error:
            require(proc.returncode != 0 and error in proc.stderr, (error, proc.stdout, proc.stderr))
            require(not out.exists(), "invalid configuration produced partial output")
            return
        require(proc.returncode == 0, (proc.stdout, proc.stderr))

        def rows(stem):
            with (out / (stem + ".csv")).open(encoding="utf-8") as f:
                data = [{k: (v if k in TEXT else float(v)) for k, v in row.items()}
                        for row in csv.DictReader(f)]
            require(all(math.isfinite(v) for row in data for k, v in row.items() if k not in TEXT),
                    "non-finite " + stem)
            return data
        result = {key: rows(key) for key in ("balance", "fields", "ports", "branches", "nodes", "loads",
                                             "tears", "node_tears")}
        result["node_boundaries"] = (rows("node_boundaries")
                                     if (out / "node_boundaries.csv").exists() else [])
        result["node_tear_energy"] = (rows("node_tear_energy")
                                      if (out / "node_tear_energy.csv").exists() else [])
        result["energy"] = rows("energy") if (out / "energy.csv").exists() else []
        if check_overwrite:
            before = (out / "branches.csv").read_bytes()
            proc = execute()
            require(proc.returncode and "output exists" in proc.stderr, "overwrote results")
            require(before == (out / "branches.csv").read_bytes(), "prior output changed")
        return result


def artery(name, sn, tn, **kw):
    return dict(label=name, sn=sn, tn=tn, M=3, L=.027, A0=6.e-5, beta=65500., Pd=BASE, **kw)


def model():
    # A and B are parallel pathways that recombine at C. D is oriented
    # backwards and draws from the FL. Both lumens have a branch at face 4.
    pair = dict(trueLumen="T", falseLumen="F", flapCompliance=4.e-9,
                taps=[dict(face=1, trueNode=501), dict(face=4, trueNode=502, falseNode=702),
                      dict(face=6, falseNode=703)],
                tears=[dict(id="a", cell=0, R=1.2e7, area=2.2e-5, Cd=.8),
                       dict(id="b", cell=6, R=2.e7)])
    wave = [[0., BASE], [.003, BASE+425.], [.01, BASE+205.], [.014, BASE-90.], [PERIOD, BASE]]
    net = [
        dict(label="T", sn=1, tn=2, xLists=X, A0=.00021, beta=70000., Pd=BASE,
             inlet=dict(type="pressure", value=wave), outlet=deepcopy(WK)),
        dict(label="F", sn=3, tn=4, xLists=X, A0=.00014, beta=55000., Pd=BASE,
             inlet="wall", outlet="wall"),
        artery("A", 501, 600, loss_proximal=.6), artery("B", 501, 600, R_proximal=1.5e7),
        artery("C", 600, 601, outletType="resistance", R_TOT=BC["R"], Pout=BASE),
        artery("D", 704, 702, inlet=deepcopy(BC), loss_distal=.4),
        artery("E", 502, 602, outlet=deepcopy(BC)),
        artery("G", 703, 705, outlet=deepcopy(WK)),
    ]
    return dict(project_name="double", outputDir="results", blood=dict(rho=RHO, mu=.0035),
                solver=dict(scheme="dissection", Ccfl=.4, order=2, Period=PERIOD, cycles=1,
                            dt=.00028, OUTPUTNSTEP=1), dissection=dict(pairs=[pair]), network=net)


def index(rows, *keys):
    grouped = defaultdict(list)
    for r in rows:
        grouped[tuple(r[k] for k in keys)].append(r)
    return grouped


def port_audit(out):
    groups = index(out["ports"], "step", "stage", "node")
    checks = {(r["step"], r["stage"], r["node"]): r for r in out["nodes"]}
    require(len(checks) == len(out["nodes"]), "duplicate junction")
    exchange, integrated = defaultdict(float), defaultdict(float)
    for r in out["node_tears"]:
        for key, sign in (("true_node", 1), ("false_node", -1)):
            exchange[r["step"], r["stage"], r[key]] += sign*r["Q_TF_m3_s"]
            integrated[r["cycle"], r[key]] += sign*r["volume_TF_m3"]
        require(r["loss_W"] >= 0., "active opening")
    supplies = {}
    for r in out["node_boundaries"]:
        key = r["step"], r["stage"], r["node"]
        require(key not in supplies, "duplicated supply")
        if key in checks:
            near(r["head_Pa"], checks[key]["head_Pa"], 0., "source and junction disagree")
        q = supplies[key] = r["injection_m3_s"]
        dt = out["balance"][int(r["step"])-1]["dt_s"]
        near(.5*dt*q, r["volume_in_m3"], 1.e-20, "integrated supply")
        near(r["head_Pa"]*q, r["power_in_W"], 1.e-16, "boundary power")
        integrated[r["cycle"], r["node"]] -= r["volume_in_m3"]
    for key, rows in groups.items():
        for r in rows:
            near(r["from_node_m3_s"], (1 if r["end"] == "sn" else -1)*r["Q_m3_s"],
                 0., "wrong orientation")
            require(r["A_m2"] > 0., "nonpositive boundary area")
        if len(rows) == 1 and key not in exchange and key not in supplies:
            require(key not in checks, "terminal called junction")
            continue
        node = checks.pop(key)
        require(node["degree"] == len(rows), "degree mismatch")
        near(node["to_tears_m3_s"], exchange[key], 1.e-19, "incorrect transfer sign")
        source = supplies.get(key, 0.)
        near(math.fsum(r["from_node_m3_s"] for r in rows)+exchange[key], source, 2.1e-17, "unbalanced node")
        power = loss = 0.
        for r in rows:
            w = r["from_node_m3_s"]
            kinetic = r["p_Pa"] + .5*RHO*(w/r["A_m2"])**2
            near(kinetic+r["head_loss_Pa"], node["head_Pa"], 2.1e-9, "total pressure")
            power += w*kinetic
            loss += w*r["head_loss_Pa"]
        require(loss >= 0., "active junction")
        near(power, node["power_W"], 2.e-15, "reported power")
        near(power+loss+node["head_Pa"]*(exchange[key]-source), 0., 5.e-13, "junction power balance")
    require(not checks, "missing ports")
    for key, rows in index(out["branches"], "cycle", "node").items():
        if len(rows) > 1 or key in integrated:
            near(math.fsum(r["net_from_node_m3"] for r in rows)+integrated[key], 0.,
                 2.1e-17, "cycle node balance")
    for r in out["balance"]:
        for k, bound in (("max_lumen_defect_m3", 1.e-17), ("system_defect_m3", 1.e-17),
                         ("blood_defect_m3", 1.e-17), ("max_node_defect_m3_s", 2.1e-17),
                         ("max_head_defect_Pa", 2.1e-9), ("max_power_defect_W", 5.e-13)):
            near(r[k], 0., bound, k)


def full_audit(cfg, out):
    """Independently integrate every physical vessel from exported RK stage flows."""
    port_audit(out)
    by_step = index(out["ports"], "step")
    by_node = index(out["ports"], "step", "stage", "node")
    profiles = index(out["fields"], "step", "vessel")
    openings = index(out["tears"], "step")
    caps = index(out["loads"], "step")
    names = {v["label"] for v in cfg["network"]}
    expected = {501: {"T", "A", "B"}, 502: {"T", "E"}, 702: {"F", "D"},
                703: {"F", "G"}, 600: {"A", "B", "C"}, 706: {"F"}, 707: {"T"}}

    def volumes(step):
        v = {}
        for name in names:
            rows = profiles[step, name]
            grid = X if name in {"T", "F"} else [0., .009, .018, .027]
            require(len(rows) == len(grid)-1, "missing cells")
            v[name] = 0.
            for j, r in enumerate(rows):
                require(r["cell"] == j, "bad global cell")
                near(r["x_m"], .5*(grid[j]+grid[j+1]), 1.e-16, "wrong cell center")
                require(r["A_m2"] > 0., "area")
                near(r["u_m_s"], r["Q_m3_s"]/r["A_m2"], 1.e-15, "velocity")
                v[name] += r["A_m2"]*(grid[j+1]-grid[j])
        for t, f in zip(profiles[step, "T"], profiles[step, "F"]):
            near(t["flap_gain_m2"]+f["flap_gain_m2"], 0., 1.e-19, "flap ledger")
            near(t["flap_gain_m2"], 4.e-9*(t["p_Pa"]-f["p_Pa"]), 1.e-19, "flap law")
        return v

    v0 = volumes(0)
    accumulated = defaultdict(float)
    loads = {v["tn"]: v["outlet"] for v in cfg["network"]
             if isinstance(v.get("outlet"), dict) and v["outlet"]["type"] == "wk3"}
    pc = {k: load["PcInit"] for k, load in loads.items()}
    previous = 0.
    external = 0.
    for step, row in enumerate(out["balance"], 1):
        dt = row["dt_s"]
        near(row["time_s"]-previous, dt, 0., "accepted time")
        require(row["step"] == step and len(by_step[step,]) == 56, "missing end or stage")
        port_volumes = defaultdict(float)
        for r in by_step[step,]:
            j, stage, v = r["node"], r["stage"], r["vessel"]
            near(r["time_s"], previous if stage == 0 else row["time_s"], 0., "stale stage")
            if j in expected:
                require(v in expected[j], ("wrong branch routing", j, v))
            if j in {3, 4}:
                near(r["Q_m3_s"], 0., 0., "blind FL")
            if v in {"T", "F"}:
                near(r["x_m"], X[int(r["face"])], 0., "unpaired cut")
            elif v == "D" and j == 704:
                near(r["p_Pa"]+r["from_node_m3_s"]*BC["R"], BASE, 2.1e-9, "reversed terminal")
            w = .5*dt*r["from_node_m3_s"]
            near(r["volume_from_node_m3"], w, 1.e-24, "RK flux weight")
            accumulated[v] += w
            port_volumes[j] += w
        for k, names_at_node in expected.items():
            for i in range(2):
                require({r["vessel"] for r in by_node[step, i, k]} == names_at_node, "missing branch")
        near(math.fsum(port_volumes.values()), row["port_in_m3"], 1.e-19, "terminal inlet ledger")
        for r in openings[step,]:
            j = int(r["cell"])
            near(r["x_m"], .5*(X[j]+X[j+1]), 1.e-16, "tear relocated by split")
            require((r["id"], j) in {("a", 0), ("b", 6)}, "bad tear ID")
            delta = profiles[step, "T"][j]["p_Pa"]-profiles[step, "F"][j]["p_Pa"]
            q = r["Q_TF_m3_s"]
            drop = (1.2e7*q+.5*RHO*q*abs(q)/(.8*2.2e-5)**2) if j == 0 else 2.e7*q
            near(delta, drop, 1.e-9, "tear law")
            accumulated["T"] -= r["step_TF_m3"]
            accumulated["F"] += r["step_TF_m3"]
        require(len(openings[step,]) == 2 and len(caps[step,]) == 2, "missing load or tear")
        system = row["port_in_m3"]
        for r in caps[step,]:
            k = r["node"]
            load = loads[k]
            old = pc[k]
            a, b = [by_node[step, i, k][0] for i in range(2)]
            rate0 = (old-load["Pout"])/load["R2"]
            predictor = old+dt*(-a["from_node_m3_s"]-rate0)/load["Cc"]
            for stage, reference in [(a, old), (b, predictor)]:
                near(stage["p_Pa"]+load["R1"]*stage["from_node_m3_s"], reference, 2.1e-9, "WK stage")
            distal = .5*dt*(rate0+(predictor-load["Pout"])/load["R2"])
            pc[k] = old+(-port_volumes[k]-distal)/load["Cc"]
            near(r["Pc_Pa"], pc[k], 1.e-8, "capacitor update")
            near(r["distal_m3"], distal, 1.e-19, "distal transfer")
            near(r["from_vessel_m3"], -port_volumes[k], 1.e-19, "proximal transfer")
            system -= port_volumes[k]+distal
        external += system
        volumes_now = volumes(step)
        for v in names:
            near(volumes_now[v]-v0[v], accumulated[v], 1.e-18, ("lost blood", v))
        stored = math.fsum(loads[k]["Cc"]*(p-loads[k]["PcInit"]) for k, p in pc.items())
        near(sum(volumes_now.values())-sum(v0.values())+stored, external, 1.e-17, "system conservation")
        previous = row["time_s"]
    near(previous, PERIOD, 0., "last step")
    for knot in cfg["network"][0]["inlet"]["value"][1:]:
        require(knot[0] in {r["time_s"] for r in out["balance"]}, "crossed a wave knot")
    by_port = index(out["ports"], "node", "vessel", "end", "face")
    for r in out["branches"]:
        data = by_port.pop((r["node"], r["vessel"], r["end"], r["face"]))
        sign = 1 if r["end"] == "sn" else -1
        for s, col in [(sign, "forward_m3"), (-sign, "reverse_m3")]:
            near(r[col], math.fsum(max(0., s*p["volume_from_node_m3"]) for p in data), 1.e-18,
                 "directional volume was sampled or netted before splitting")
        mean_p = math.fsum(p["p_Pa"]*.5*out["balance"][int(p["step"])-1]["dt_s"] for p in data)/PERIOD
        near(mean_p, r["mean_p_Pa"], 1.e-8, "mean pressure")
    require(not by_port, "missing cycle summary")


def explicit(cfg):
    """Replace each automatic paired cut with two distinct legacy sn/tn edges."""
    cfg = deepcopy(cfg)
    t, f, *net = cfg["network"]
    old = cfg["dissection"]["pairs"][0]
    pairs = []
    faces, tn, fn = [0, 1, 4, 6, 8], [1, 501, 502, 707, 2], [3, 706, 702, 703, 4]
    for i, (a, b) in enumerate(zip(faces, faces[1:])):
        pair = dict(trueLumen="T"+str(a), falseLumen="F"+str(a), flapCompliance=4.e-9)
        pair["tears"] = [dict(o, cell=o["cell"]-a) for o in old["tears"] if a <= o["cell"] < b]
        pairs.append(pair)
        for source, nodes in [(t, tn), (f, fn)]:
            v = dict(source, label=source["label"]+str(a), sn=nodes[i], tn=nodes[i+1], xLists=X[a:b+1])
            for key in ("gamma_profile", "wall_kernel"):
                if isinstance(v.get(key), list):
                    v[key] = v[key][a:b]
            if a:
                del v["inlet"]
            if b != len(X)-1:
                del v["outlet"]
            net.append(v)
    cfg["dissection"]["pairs"] = pairs
    cfg["network"] = net[::-1]
    return cfg


def compare(reference, alternate, split=False, reversed_d=False):
    rows = {}
    for r in alternate["fields"]:
        label, cell = r["vessel"], r["cell"]
        if split and r["partner"]:
            cell += int(label[1:])
            label = label[0]
        if reversed_d and label == "D":
            cell = 2-cell
        rows[r["step"], label, cell] = r
    for ref in reference["fields"]:
        name = ref["vessel"]
        got = rows.pop((ref["step"], name, ref["cell"]))
        near(got["time_s"], ref["time_s"], 1.e-13, "case clock mismatch")
        near(got["p_Pa"], ref["p_Pa"], 1.e-7, "pressure after renumbering")
        near(got["A_m2"], ref["A_m2"], 1.e-15, "area after renumbering")
        sign = -1 if reversed_d and name == "D" else 1
        near(got["Q_m3_s"]*sign, ref["Q_m3_s"], 1.e-14, "flow after renumbering")
        if "WSS_Pa" in ref:
            near(got["WSS_Pa"]*sign, ref["WSS_Pa"], 1.e-8, "signed shear after renumbering")
    require(not rows, "extra split cells")


def mechanics():
    # With only an open true branch, a sealed FL must respond mechanically
    # while its own integrated blood volume remains fixed.
    cfg = model()
    t, f, *rest = cfg["network"]
    branch = next(v for v in rest if v["label"] == "E")
    cfg["network"] = [t, f, branch]
    pair = dict(trueLumen="T", falseLumen="F", taps=[dict(face=4, trueNode=502)], flapCompliance=4.e-9)
    cfg["dissection"] = pair
    for c in (0., 4.e-9):
        pair["flapCompliance"] = c
        out = run(cfg)
        port_audit(out)
        peak = 0.
        for (step, label), data in index(out["fields"], "step", "vessel").items():
            if label != "F":
                continue
            peak = max(peak, max(abs(r["p_Pa"]-BASE) for r in data))
            vol = math.fsum(r["A_m2"]*(X[i+1]-X[i]) for i, r in enumerate(data))
            near(vol, X[-1]*.00014, 2.e-18, "sealed FL volume")
        require(peak > 1. if c else peak < 1.e-8, ("wrong flap response", c, peak))
    # Pressure offset between lumens at rest, variable materials, abrupt
    # cross-section changes, one-cell split, and a degree-four junction.
    cfg = model()
    pair = cfg["dissection"]["pairs"][0]
    pair.pop("tears")
    pair.update(wall="linear", flapCompliance=[1.e-9*(i+1) for i in range(8)])
    for v in cfg["network"]:
        p = 7700. if v["label"] in {"F", "G", "D"} else 8130.
        v["Pinit"] = p
        if v["label"] in {"T", "F"}:
            v["A0"] = [v["A0"]*(1.-.02*i) for i in range(8)]
        else:
            v.pop("A0")
            v.update(Rp=.0048, Rd=.0041)
        if "outletType" in v:
            v["Pout"] = p
        for end in ["inlet", "outlet"]:
            if end in v and v[end] != "wall":
                v[end] = dict(type="pressure", value=p)
    out = run(cfg)
    port_audit(out)
    for r in out["fields"]:
        near(r["p_Pa"], 7700. if r["vessel"] in {"F", "G", "D"} else 8130., 1.e-7, "equilibrium p")
        near(r["Q_m3_s"], 0., 1.e-14, "rest leaked at tap")


def junction_tear():
    cfg = model()
    tear = dict(id="bridge", trueNode=502, falseNode=702, R=1.3e7, area=1.5e-5, Cd=.78)
    cfg["dissection"]["nodeTears"] = [tear]
    out = run(cfg)
    full_audit(cfg, out)
    compare(out, run(explicit(cfg)), split=True)
    heads = {(r["step"], r["stage"], r["node"]): r["head_Pa"] for r in out["nodes"]}
    require(len(out["node_tears"]) == 2*len(out["balance"]), "incomplete tear stages")
    forward = reverse = 0.
    for r in out["node_tears"]:
        a, b = r["step"], r["stage"]
        q = r["Q_TF_m3_s"]
        drop = heads[a, b, 502]-heads[a, b, 702]
        near(drop, r["delta_head_Pa"], 1.e-10, "wrong opening heads")
        near(drop, tear["R"]*q+.5*RHO*q*abs(q)/(tear["area"]*tear["Cd"])**2, 1.e-9, "nodal law")
        near(drop*q, r["loss_W"], 1.e-17, "opening dissipation")
        v = .5*out["balance"][int(a)-1]["dt_s"]*q
        forward += max(0., v)
        reverse += max(0., -v)
        near(forward, r["forward_m3"], 1.e-19, "forward transfer")
        near(reverse, r["reverse_m3"], 1.e-19, "reverse transfer")
    require(forward > 1.e-9, "missing opening flux")
    cfg["network"][1]["Pinit"] = BASE+320.
    out = run(cfg)
    port_audit(out)
    require(out["node_tears"][-1]["reverse_m3"] > 1.e-9, "no FL -> TL reversal")
    tear["falseNode"] = 703
    run(cfg, "paired end")
    tear["falseNode"] = 702
    cfg["dissection"]["nodeTears"].append(deepcopy(tear))
    run(cfg, "unique id")


def node_boundaries():
    cfg = model()
    cfg["network"] = cfg["network"][:2]
    for v in cfg["network"]:
        del v["inlet"], v["outlet"]
    pair = cfg["dissection"]["pairs"][0]
    pair.pop("tears")
    pair["taps"] = [dict(face=4, falseNode=90)]
    wave = [[0., 0.], [.0021, 1.2e-5], [.005, 5.e-6], [.014, -8.e-6], [PERIOD, 0.]]
    sources = [dict(node=1, type="flow", value=wave), dict(node=2, **BC),
               dict(node=90, type="pressure", value=BASE+9.)]
    cfg["dissection"].update(nodeBoundaries=sources, nodeTears=[
        dict(id="entry", trueNode=1, falseNode=3, R=2.e7),
        dict(id="exit", trueNode=2, falseNode=4, R=1.8e7, area=3.e-5)])
    cfg["solver"].update(OUTPUTNSTEP=6, cycles=2)
    out = run(cfg, check_overwrite=True)
    port_audit(out)
    detailed = deepcopy(cfg)
    detailed["solver"].update(energy_audit=True, OUTPUTNSTEP=1)
    energy_audit(run(detailed))
    require(len(out["node_boundaries"]) == 6*len(out["balance"]), "incomplete stage supplies")
    integrals = defaultdict(float)
    inlet = defaultdict(float)
    for r in out["node_boundaries"]:
        q, h = r["injection_m3_s"], r["head_Pa"]
        integrals[r["step"]] += r["volume_in_m3"]
        if r["node"] == 90:
            near(h, BASE+9., 2.1e-9, "tap head")
        elif r["node"] == 2:
            near(h+BC["R"]*q, BASE, 2.1e-9, "outlet resistance")
        else:
            t = max(0., min(PERIOD, r["time_s"]-(r["cycle"]-1)*PERIOD))
            (a, u), (b, v) = next((a, b) for a, b in zip(wave, wave[1:]) if a[0] <= t <= b[0])
            near(q, u+(v-u)*(t-a)/(b-a), 1.e-19, "supply waveform")
            inlet[r["cycle"]] += r["volume_in_m3"]
    expected = sum(.5*(b-a)*(v+u) for (a, u), (b, v) in zip(wave, wave[1:]))
    for cycle in (1, 2):
        near(inlet[cycle], expected, 1.e-20, "signed inlet integral")
    for r in out["balance"]:
        near(r["port_in_m3"], integrals[r["step"]], 1.e-20, "supply counted twice")
    cfg["solver"].update(outputSamples=40)
    run(cfg, "choose outputSamples")
    cfg["solver"].pop("OUTPUTNSTEP")
    phased = run(cfg)
    port_audit(phased)
    expected = [0.]+[PERIOD+PERIOD*(j/40) for j in range(1, 41)]
    actual = [r["time_s"] for r in phased["fields"] if r["cell"] == 0 and r["vessel"] == "T"]
    require(actual == expected, "network right-closed sample grid")
    require({r["time_s"] for r in phased["balance"]} >= set(expected[1:]), "missing accepted time")
    require(len(phased["node_boundaries"]) == 6*len(phased["balance"]), "decimated source ledger")
    cfg["solver"]["outputSamples"] = -1
    run(cfg, "outputSamples must be positive")
    cfg["solver"]["outputSamples"] = 1
    cfg["network"][0]["inlet"] = "wall"
    run(cfg, "isolated vessel end")
    del cfg["network"][0]["inlet"]
    sources.append(deepcopy(sources[0]))
    run(cfg, "duplicate boundary")
    sources[-1]["node"] = 8102
    run(cfg, "unknown node")
    sources[-1]["area"] = 1.e-5
    run(cfg, "unsupported key")
    sources.pop()
    sources[0]["value"][-1][1] = 1.e-7
    run(cfg, "continuous period")


def energy_audit(out):
    """Read the flux and nodal ledgers independently of energy.csv."""
    require(len(out["balance"]) == len(out["energy"]), "energy clock")
    ports = index(out["ports"], "step")
    nodes = index(out["nodes"], "step")
    supplies = index(out["node_boundaries"], "step")
    holes = index(out["node_tears"], "step", "id")
    masses = {(r["step"], r["id"]): r for r in out["node_tear_energy"]}
    names = sorted({r["id"] for r in out["node_tears"]})
    for balance, e in zip(out["balance"], out["energy"]):
        step, dt = balance["step"], balance["dt_s"]
        require(all(e[k] == balance[k] for k in ("step", "time_s", "dt_s")), "stale energy row")
        internal = {r["node"] for r in nodes[step,]}
        work = .5*dt*math.fsum(r["power_in_W"] for r in supplies[step,])
        branch = 0.
        for r in ports[step,]:
            if r["node"] in internal:
                branch += r["volume_from_node_m3"]*r["head_loss_Pa"]
            else:
                speed = r["Q_m3_s"]/r["A_m2"]
                work += r["volume_from_node_m3"]*(r["p_Pa"]+.5*RHO*speed*speed)
        near(e["work_in_J"], work, 1.e-17, "external hydraulic work")
        near(e["branch_loss_J"], branch, 1.e-18, "branch loss")
        opening = dissipated = quadrature = 0.
        for name in names:
            a, b = holes[step, name]
            if (step, name) in masses:
                record = masses[step, name]
                opening += record["delta_energy_J"]
                dissipated += record["loss_J"]
                quadrature += .5*dt*math.fsum(v["Q_TF_m3_s"]*v["delta_head_Pa"]
                                              for v in (a, b))-record["work_J"]
            else:
                dissipated += .5*dt*(a["loss_W"]+b["loss_W"])
        near(e["opening_delta_J"], opening, 1.e-19, "global opening storage")
        near(e["node_hydraulic_loss_J"], dissipated, 3.e-16, "opening losses")
        near(e["opening_quadrature_J"], quadrature, 1.e-17, "opening work convention")
        require(all(v >= 0. for k, v in e.items() if k.endswith("_loss_J")), "negative loss")
        near(e["work_in_J"], math.fsum(v for k, v in e.items() if k.endswith("_J")
                                         and k != "work_in_J"), 1.e-17, "energy totals")


def inertial_tear():
    cfg = model()
    cfg["solver"]["wall_friction"] = "zielke"
    tear = dict(id="inertia", trueNode=502, falseNode=702, R=1.3e7, area=1.5e-5, Cd=.78,
                inertance=2.4e5, Qinit=-1.1e-6)
    cfg["dissection"]["nodeTears"] = [tear]
    original = run(cfg)
    require(not original["energy"], "unexpected default energy output")
    cfg["solver"]["energy_audit"] = True
    out = run(cfg)
    full_audit(cfg, out)
    energy_audit(out)
    require(all(out[k] == original[k] for k in original if k != "energy"), "audit changed simulation")
    split = run(explicit(cfg))
    energy_audit(split)
    compare(out, split, split=True)
    for a, b in zip(out["energy"], split["energy"]):
        for key in a:
            near(a[key], b[key], 1.e-14, "energy after splitting: "+key)
    require(len(out["node_tear_energy"]) == len(out["balance"]), "missing energy ledger")
    heads = {(r["step"], r["stage"], r["node"]): r["head_Pa"] for r in out["nodes"]}

    def drag(q):
        return tear["R"]*q+.5*RHO*q*abs(q)/(tear["area"]*tear["Cd"])**2

    old = tear["Qinit"]
    total_work = loss = 0.
    reversal = releasing = False
    for i, row in enumerate(out["node_tear_energy"]):
        dt = out["balance"][i]["dt_s"]
        stages = out["node_tears"][2*i:2*i+2]
        q0, q1 = (r["Q_TF_m3_s"] for r in stages)
        h0, h1 = (heads[i+1, j, 502]-heads[i+1, j, 702] for j in range(2))
        reversal |= q0*q1 < 0.
        releasing |= q1*h1 < 0.
        near(old, q0, 0., "previous step flow lost")
        near(row["Q0_m3_s"], q0, 0., "start discharge")
        near(row["Q1_m3_s"], q1, 0., "end discharge")
        for j, q in enumerate((q0, q1)):
            near(stages[j]["loss_W"], q*drag(q), 1.e-17, "inertia added to dissipation")
        volume = .5*dt*(q0+q1)
        impulse = .5*dt*(h0+h1-drag(q0)-drag(q1))
        near(tear["inertance"]*(q1-q0), impulse, 1.2e-9*dt+1.e-15, "opening impulse")
        change = .5*tear["inertance"]*(q1*q1-q0*q0)
        work = volume*.5*(h0+h1)
        dissipated = volume*.5*(drag(q0)+drag(q1))
        near(row["energy_J"], .5*tear["inertance"]*q1*q1, 1.e-19, "kinetic energy")
        near(row["delta_energy_J"], change, 1.e-19, "kinetic change")
        near(row["work_J"], work, 1.e-19, "pressure work")
        near(row["loss_J"], dissipated, 1.e-19, "loss")
        require(row["loss_J"] >= 0., "active hole")
        near(row["defect_J"], 0., 1.e-17, "energy residual")
        old = q1
        total_work += work
        loss += dissipated
    near(total_work-loss, .5*tear["inertance"]*(old*old-tear["Qinit"]**2), 1.e-16,
         "integrated opening energy")
    require(reversal and releasing, "missing reversal or stored-energy release")
    tear["inertance"] = -2.
    run(cfg, "invalid nodal tear inertance")
    tear.pop("inertance")
    run(cfg, "requires positive inertance")


def variable_drag(cfg, reference):
    profiled = deepcopy(cfg)
    for tube in profiled["network"]:
        tube["gamma_profile"] = [9.]*tube.get("M", len(X)-1)
    compare(reference, run(profiled))
    for i, tube in enumerate(profiled["network"]):
        tube["gamma_profile"] = [2.+.4*j+.3*i for j in range(len(tube["gamma_profile"]))]
    out = run(profiled)
    full_audit(profiled, out)
    compare(out, run(explicit(profiled)), split=True)
    for name in ("T", "F", "D"):
        require(any(abs(a["p_Pa"]-b["p_Pa"]) > 1.e-5
                    for a, b in zip(reference["fields"], out["fields"])
                    if a["vessel"] == name and a["time_s"] == b["time_s"]),
                "missing local friction response in "+name)


def section_friction():
    cfg = model()
    kernel = dict(resistance_ratio=1.2, perimeter_ratio=1.05, modes=[[20., 2.], [150., 3.]])
    t, f = cfg["network"][:2]
    t["wall_kernel"] = kernel
    run(cfg, "wall_kernel requires")
    cfg["solver"]["wall_friction"] = "zielke"
    t["gamma_profile"] = 2.
    run(cfg, "already specifies")
    del t["gamma_profile"]
    for bad, token in [([kernel]*2, "expected M"), (dict(kernel, modes=[]), "1 to 34"),
                       (dict(kernel, modes=[[i+1., .1] for i in range(35)]), "1 to 34"),
                       (dict(kernel, perimeter_ratio=.7), "shape factors"),
                       (dict(kernel, resistance_ratio=.8), "shape factors"),
                       (dict(kernel, modes=[[10., -1.]]), "positive weights"),
                       (dict(kernel, modes=[[10., 2.], [8., 2.]]), "increasing"),
                       (dict(kernel, modes=[[0., 2.]]), "positive rates"),
                       (dict(kernel, modes=[[3.]]), "rate, gain"),
                       (dict(kernel, unused=1.), "unsupported key")]:
        t["wall_kernel"] = bad
        run(cfg, token)
    t["wall_kernel"] = kernel
    out = run(cfg)
    t["wall_kernel"] = [kernel]*(len(X)-1)
    compare(out, run(cfg))  # FL still circular
    f["wall_kernel"] = [dict(kernel, resistance_ratio=1.3+.1*i,
                             modes=[[12.+i, 1.+.1*i], [100.+i, 4.]]) for i in range(len(X)-1)]
    d = cfg["network"][5]
    d["wall_kernel"] = [dict(kernel, resistance_ratio=1.1+.1*i) for i in range(d["M"])]
    custom = run(cfg)
    full_audit(cfg, custom)
    compare(custom, run(explicit(cfg)), split=True)
    d["sn"], d["tn"] = d["tn"], d["sn"]
    d["outlet"] = d.pop("inlet")
    d["loss_proximal"] = d.pop("loss_distal")
    d["wall_kernel"].reverse()
    compare(custom, run(cfg), reversed_d=True)
    for label in ("F", "D"):
        require(any(abs(a["WSS_Pa"]-b["WSS_Pa"]) > 1.e-6
                    for a, b in zip(out["fields"], custom["fields"])
                    if a["vessel"] == label and a["time_s"] == b["time_s"]),
                "missing section kernel response for "+label)


def friction():
    cfg = model()
    cfg["solver"]["wall_friction"] = "zielke"
    out = run(cfg)
    full_audit(cfg, out)
    for vessel in cfg["network"]:
        data = [r["WSS_Pa"] for r in out["fields"] if r["vessel"] == vessel["label"]]
        require(data[0] == 0. and max(map(abs, data)) > 1.e-7, "missing wall shear")
        vessel["gamma_profile"] = [2.]*vessel.get("M", len(X)-1)
    compare(out, run(explicit(cfg)), split=True)
    d = cfg["network"][5]
    d["sn"], d["tn"] = d["tn"], d["sn"]
    d["outlet"] = d.pop("inlet")
    d["loss_proximal"] = d.pop("loss_distal")
    compare(out, run(cfg), reversed_d=True)
    cfg["blood"]["mu"] = 0.
    run(cfg, "positive viscosity")
    cfg["solver"]["wall_friction"] = "unknown"
    run(cfg, "quasi_steady or zielke")


def validation():
    def reject(token, change):
        cfg = model()
        change(cfg["network"], cfg["dissection"]["pairs"][0])
        run(cfg, token)

    reject("unaligned", lambda v, p: v[1].update(xLists=X[:3]+[math.nextafter(X[3], 1.)]+X[4:]))
    reject("face counts", lambda v, p: v[1].update(xLists=X[:-1]))
    reject("distinct interior", lambda v, p: p["taps"].append(dict(face=4, trueNode=501)))
    reject("distinct interior", lambda v, p: p["taps"][0].update(face=0))
    reject("distinct true/false", lambda v, p: p["taps"][1].update(trueNode=702))
    reject("no branch", lambda v, p: p["taps"][1].update(trueNode=987))
    reject("terminal data", lambda v, p: v[2].update(inlet="wall"))
    reject("terminal data", lambda v, p: v[-1].pop("outlet"))
    reject("duplicated vessel", lambda v, p: v[3].update(label="A"))
    reject("unknown or reused", lambda v, p: p.update(falseLumen="T"))
    reject("share hydraulic", lambda v, p: (v[1].update(tn=1), v[1].pop("outlet"), v[0].pop("inlet")))
    reject("invalid node", lambda v, p: v[2].update(loss_proximal=-.1))
    reject("invalid three-element", lambda v, p: v[-1]["outlet"].update(Cc=0))
    reject("invalid or duplicated opening", lambda v, p: p["tears"][0].update(cell=8))
    reject("invalid or duplicated opening", lambda v, p: p["tears"][0].update(id="b"))
    reject("choose R_TOT", lambda v, p: v[4].update(R1=2.e8))
    reject("unsupported key", lambda v, p: v[0].update(unused_wall_model=42))
    reject("two subcritical", lambda v, p: v[0].update(Qinit=.008))
    cfg = model()
    cfg["dissection"]["pairs"].append(deepcopy(cfg["dissection"]["pairs"][0]))
    run(cfg, "reused lumen")
    cfg = model()
    cfg["solver"].update(Ccfl=.51)
    run(cfg, "CFL")


def main():
    friction()
    section_friction()
    inertial_tear()
    cfg = model()
    out = run(cfg, check_overwrite=True)
    require("WSS_Pa" not in out["fields"][0] and not out["node_tear_energy"],
            "changed default schema")
    full_audit(cfg, out)
    variable_drag(cfg, out)
    # Both a paired lumen and an ordinary artery terminate in WK3 loads.
    # Exercise the pressure limit and a near-occlusion with flow reversal.
    for r1 in (0., 1.e12):
        loaded = deepcopy(cfg)
        for v in loaded["network"]:
            if v["tn"] in (2, 705):
                v["outlet"]["R1"] = r1
        result = run(loaded)
        full_audit(loaded, result)
        if r1:
            for row in result["branches"]:
                if row["node"] in (2, 705):
                    require(min(row["forward_m3"], row["reverse_m3"]) > 1.e-14,
                            "high-resistance WK3 lost a flow direction")
    compare(out, run(explicit(cfg)), split=True)
    rev = deepcopy(cfg)
    d = rev["network"][5]
    d["sn"], d["tn"] = d["tn"], d["sn"]
    d["outlet"] = d.pop("inlet")
    d["loss_proximal"] = d.pop("loss_distal")
    rev["network"].reverse()
    compare(out, run(rev), reversed_d=True)
    file_cfg = deepcopy(cfg)
    entry = file_cfg["network"][0]
    waveform = "".join(f"{t} {p}\n" for t, p in entry["inlet"]["value"])
    entry["inlet"] = "P"
    entry["inlet file"] = "inlet.txt"
    compare(out, run(file_cfg, wave=waveform))
    run(file_cfg, "continuous period", wave="0 8000\n0.021 8001\n")
    cfg["solver"].update(cycles=3, outputCycles=1, OUTPUTNSTEP=100000, order=1)
    multi = run(cfg)
    require({r["cycle"] for r in multi["branches"]} == {1, 2, 3}, "missing cycle summary")
    require({r["time_s"] for r in multi["fields"]} == {0., 2*PERIOD, 3*PERIOD}, "output cycles")
    port_audit(multi)
    mechanics()
    junction_tear()
    node_boundaries()
    validation()
    fixture = run(SAMPLE.with_name("rudenick.yaml").read_text(encoding="utf-8"),
                  sample_dir="results-rudenick")
    require(len(fixture["node_boundaries"]) == 4*len(fixture["balance"]), "fixture supplies")
    require(max(abs(r["system_defect_m3"]) for r in fixture["balance"]) < 1.e-17, "fixture balance")
    for name in ("proximal", "distal"):
        last = next(r for r in reversed(fixture["node_tears"]) if r["id"] == name)
        require(min(last["forward_m3"], last["reverse_m3"]) > 1.e-8, "fixture reversal")
    sample = run(SAMPLE.read_text(encoding="utf-8"))
    port_audit(sample)
    require(len(sample["branches"]) == 32, "sample port count")
    require(len(sample["loads"]) == len(sample["balance"])*5, "missing Windkessel")
    require({r["id"] for r in sample["tears"]} == {"entry", "reentry"}, "tears")
    require(sample["balance"][-1]["time_s"] == .8, "example duration")
    branches = {r["vessel"]: r for r in sample["branches"] if r["end"] == "sn"}
    for name, node in [("F_middle", 202), ("F_lower", 203), ("T_upper", 101), ("T_middle", 102)]:
        require(branches[name]["node"] == node and branches[name]["net_from_node_m3"] > 1.e-8, name)
    print("network CSV, cuts, orientation, mechanics, waveform, rejection and example checks passed")


if __name__ == "__main__":
    main()
