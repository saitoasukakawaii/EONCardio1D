#!/usr/bin/env python3
"""Audit accepted native exchange and all sampled phase states independently."""
import argparse
import csv
from itertools import islice
import math
import hashlib
import json
import pathlib
import numpy as np
import yaml

def digest(path):
    with path.open("rb") as stream:
        h=hashlib.sha256()
        for block in iter(lambda:stream.read(1024*1024), b""):
            h.update(block)
        return h.hexdigest()


def batches(path, block=16384):
    """Keep the multi-cycle step ledger bounded in memory."""
    with path.open(newline="") as stream:
        names=next(csv.reader(stream), None)
        if not names or len(set(names)) != len(names) or any(not n for n in names):
            raise ValueError("missing or duplicate evidence column: "+str(path))
        dtype=np.dtype([(n, "f8") for n in names])
        while lines:=list(islice(stream, block)):
            if any(not line.strip() for line in lines):
                raise ValueError("empty evidence row: "+str(path))
            x=np.loadtxt(lines, dtype=dtype, delimiter=",", comments=None, ndmin=1)
            if not np.isfinite(x.view(np.float64)).all():
                raise ValueError("nonfinite numeric evidence: "+str(path))
            yield x


def read(path):
    parts=list(batches(path))
    if not parts:
        raise ValueError("empty evidence: "+str(path))
    return parts[0] if len(parts)==1 else np.concatenate(parts)


def err(v):
    return float(np.max(np.abs(v), initial=0.))


def ledger(root, bindings, phase, volume1, volume0, cap, cap0, method):
    ids=list(bindings)
    counters=dict.fromkeys(("iterations","evaluations","jacobians","backtracks","reused","fallback"),0)
    beat_start=np.r_[0.,phase["t"][phase["phase"]==1.]]
    pressure=flow=0.
    last_start=beat_start[-2]
    last_inward={k:0. for k in ids}
    expected={"t0","t1","dt","v1_before","v1_after","v0_before","v0_after","rejected"}
    expected.update(prefix+k for k in ids for prefix in ("p_","dv1_","dv0_","w1_","w0_"))
    clock=mass=local1=local0=inventory_cont=flux=work=inv_sample=0.
    iv=previous=None
    observed=accepted=rejected=small=n0=n1=0
    shortest=math.inf
    longest=0.
    for step in batches(root/"steps.csv"):
        # Old datasets had no substep receipts. Keep them auditable and
        # distinguish them from runs with independently checked RK counts.
        columns=set(step.dtype.names)
        reported=columns==expected|{"n1","n0"}|set(counters)
        counts=reported or columns==expected|{"n1","n0"}
        if not counts and columns!=expected:
            raise ValueError("step columns do not match the configured ports")
        if method=="broyden" and not reported:
            raise ValueError("Broyden window without solver counters")
        if reported:
            for name in counters:
                if np.any(step[name]<0) or np.any(step[name]!=np.floor(step[name])):
                    raise ValueError("invalid solver counter: "+name)
                counters[name]+=int(np.sum(step[name]))
            # Every successful attempt has a fresh residual and final replay.
            # Each refreshed column needs at least two perturbation probes.
            minimum=2+step["iterations"]+(1+2*len(ids))*step["jacobians"]
            if (np.any(step["evaluations"]<minimum) or np.any(step["iterations"]>20) or
                    np.any(step["reused"]>1) or np.any(step["fallback"]>1) or
                    np.any((step["reused"]!=0)&np.isin(step["t0"],beat_start))):
                raise ValueError("inconsistent solver counters")
            if method=="newton" and (np.any(step["reused"]) or np.any(step["fallback"]) or
                    np.any(step["jacobians"]!=step["iterations"])):
                raise ValueError("inconsistent Newton counters")
        if (np.any(step["dt"]<=0.) or np.any(step["dt"]>cap+1.e-12) or
                np.any(step["t1"]<=step["t0"]) or np.any(step["rejected"]<0) or
                np.any(step["rejected"]!=np.floor(step["rejected"]))):
            raise ValueError("invalid time step or rejection count")
        shortest=min(shortest,float(np.min(step["dt"])))
        longest=max(longest,float(np.max(step["dt"])))
        small+=int(np.count_nonzero(step["dt"]<cap*1.e-6))
        if counts:
            tol=np.minimum(.25*cap0,4*np.finfo(float).eps*np.maximum(abs(step["t0"]),abs(step["t1"])))
            pieces=np.maximum(1.,np.ceil((step["t1"]-step["t0"]-tol)/cap0))
            if (np.any(step["n0"]!=pieces) or np.any(step["n1"]<1.) or
                    np.any(step["n1"]!=np.floor(step["n1"]))):
                raise ValueError("invalid 1D or 0D subdivision counts")
            n0+=int(np.sum(step["n0"]))
            n1+=int(np.sum(step["n1"]))
        if previous is None:
            if step["t0"][0]!=0.:
                raise ValueError("missing initial step")
            iv=step["v1_before"][0]+step["v0_before"][0]
        else:
            clock=max(clock,abs(step["t0"][0]-previous["t1"]))
            inventory_cont=max(inventory_cont,abs(step["v1_before"][0]-previous["v1_after"]),
                               abs(step["v0_before"][0]-previous["v0_after"]))
        clock=max(clock,err(step["t1"]-step["t0"]-step["dt"]),
                  err(step["t0"][1:]-step["t1"][:-1]))
        mass=max(mass,err(step["v1_after"]+step["v0_after"]-iv),
                 err(step["v1_before"]+step["v0_before"]-iv))
        inventory_cont=max(inventory_cont,err(step["v1_before"][1:]-step["v1_after"][:-1]),
                           err(step["v0_before"][1:]-step["v0_after"][:-1]))
        total1=np.zeros(len(step))
        total0=np.zeros(len(step))
        last=step["t0"]>=last_start
        for k in ids:
            v1,v0=step["dv1_"+k],step["dv0_"+k]
            p,w1,w0=step["p_"+k],step["w1_"+k],step["w0_"+k]
            last_inward[k]-=float(np.sum(v1[last],dtype=np.longdouble))
            total1+=v1
            total0+=v0
            flux=max(flux,err(v1-v0))
            flow=max(flow,err((v1-v0)/step["dt"]))
            work=max(work,err(w1-w0),err(w1-p*v1),err(w0-p*v0))
        local1=max(local1,err(step["v1_after"]-step["v1_before"]+total1))
        local0=max(local0,err(step["v0_after"]-step["v0_before"]-total0))
        end=int(np.searchsorted(phase["t"],step["t1"][-1],side="right"))
        sl=slice(observed,end)
        ix=np.searchsorted(step["t1"],phase["t"][sl])
        if np.any(ix>=len(step)) or err(step["t1"][ix]-phase["t"][sl])>1.e-12:
            raise ValueError("phase sample does not match an accepted endpoint")
        for k,name in bindings.items():
            pressure=max(pressure,err(phase["p0_"+name][sl]-step["p_"+k][ix]))
        inv_sample=max(inv_sample,err(volume1[sl]-step["v1_after"][ix]),
                       err(volume0[sl]-step["v0_after"][ix]))
        previous=step[-1]
        observed=end
        accepted+=len(step)
        rejected+=int(np.sum(step["rejected"]))
    if observed!=len(phase) or previous is None or previous["t1"]!=phase["t"][-1]:
        raise ValueError("step ledger must end at the last phase")
    inv_sample=max(inv_sample,err(volume0+volume1-iv))
    grid={"min_dt_s":shortest,"max_dt_s":longest,"steps_below_one_millionth_cap":small,
          "1d_substeps":n1 or None,"0d_substeps":n0 or None,
          "interface_solver":method,"accepted_attempt_counters":counters if reported else None,
          "last_cycle_net_into_1d_m3":last_inward}
    return {"clock_s":float(clock),"global_inventory_m3":mass,"1d_step_residual_m3":local1,
            "0d_step_residual_m3":local0,"inventory_continuity_m3":float(inventory_cont),
            "port_exchange_m3":flux,"port_work_j":work,"port_pressure_pa":pressure,
            "port_average_flow_m3_s":flow,"phase_reconstructed_inventory_m3":inv_sample},accepted,rejected,grid


def cycle_history(path, periodic, smoke, max_cycles):
    with path.open(newline="") as f:
        rows=list(csv.reader(f))
    if (len(rows)!=len(periodic)+2 or rows[0]!=["cycle","relative_error","stable","converged"]
            or rows[1]!=["1","","0","0"] or len(rows)-1>max_cycles):
        raise ValueError("invalid cycle ledger")
    streak=0
    converged=False
    for i,(row,computed) in enumerate(zip(rows[2:],periodic),2):
        if converged:
            raise ValueError("continued past the registered convergence test")
        error=computed["worst"]
        streak=streak+1 if error<1.e-3 else 0
        converged=i>=5 and streak>=2
        if (len(row)!=4 or row[0]!=str(i) or not math.isclose(float(row[1]),error,rel_tol=1.e-11,abs_tol=1.e-14)
                or row[2:]!=[str(streak),str(int(converged))]):
            raise ValueError("cycle status inconsistent with phase records")
    if smoke and len(rows)!=2:
        raise ValueError("smoke case must run exactly one cycle")
    return converged


def phase_inventory(phase, one, zero):
    volume1=np.zeros(len(phase))
    volume0=np.zeros(len(phase))
    wall_error=storage_error=resistor_error=0.
    for vessel in one["network"]:
        label=vessel["label"]
        def field(name):
            return np.column_stack([phase[f"{name}_{label}_{i}"] for i in range(vessel["M"])])
        area=field("a1")
        if np.any(area<=0):
            raise ValueError("nonpositive cell area")
        volume1+=np.sum(area,axis=1)*vessel["L"]/vessel["M"]
        # Uniform elastic walls used by prepare_coupled_cases.py.
        if {"R0","E","h0"}<=vessel.keys() and not vessel.get("viscoelastic") and "phi_visco" not in vessel:
            ratio=area/(math.pi*vessel["R0"]**2)
            h=vessel["h0"]/vessel["R0"]
            stiffness=vessel["E"]/(1.-one["blood"]["sigma"]**2)
            if vessel.get("vesselType")=="vein":
                p=vessel.get("K",stiffness*h**3/12.)*(ratio**10-ratio**(-1.5))
            else:
                p=vessel.get("Pd",0.)+stiffness*h*(np.sqrt(ratio)-1.)
            wall_error=max(wall_error,err(field("p1")-p-vessel.get("Pext",0.)))
    for k in phase.dtype.names:
        if k.startswith("v0_"):
            volume0+=phase[k]
    for module in zero["modules"]:
        if module["type"]=="C" and set(module)=={"name","type","C","Vinit"}:
            k=module["name"]
            storage_error=max(storage_error,err(phase["p0_"+k]-133.322387415e6*phase["v0_"+k]/module["C"]))
        if module["type"]=="R" and set(module)=={"name","type","from","to","R"}:
            dp=phase["p0_"+module["from"]]-phase["p0_"+module["to"]]
            flow=phase["q0_"+module["name"]]
            resistor_error=max(resistor_error,err(flow-dp/(133.322387415e6*module["R"])))
        if module["type"]=="Pressure" and np.any(phase["v0_"+module["name"]]!=0.):
            raise ValueError("pressure ports cannot store volume")
    return volume1,volume0,wall_error,storage_error,resistor_error


def check_channels(phase,one,zero):
    labels=set(phase.dtype.names[3:])
    # A missing cell flow or valve series could otherwise make the periodicity
    # test pass merely because its most variable channel is no longer scored.
    required={f"{prefix}_{v['label']}_{j}" for v in one["network"] for j in range(v["M"])
              for prefix in ("a1","q1","p1")}
    motion=hearts=0
    for m in zero["modules"]:
        if m["type"] in ("Chamber","C","Pressure"):
            required.update((f"p0_{m['name']}",f"v0_{m['name']}"))
        if m["type"] in ("MynardValve","Bed","R"):
            required.add(f"q0_{m['name']}")
        motion+=m["type"]=="MynardValve"
        hearts+=m["type"]=="MynardHeart"
    required.update(f"motion_{i}" for i in range(motion))
    required.update(f"ppc_mmHg_{i}" for i in range(hearts))
    if not required<=labels:
        raise ValueError(f"missing phase channels: {sorted(required-labels)}")


def audit(root,smoke):
    c=yaml.safe_load((root/"case.yaml").read_text())
    z=yaml.safe_load((root/"zero-d.yaml").read_text())
    one=yaml.safe_load((root/"one-d.yaml").read_text())
    hr=float(z["hr"])
    phases=c["phases"]
    if (not 0.<hr<math.inf or not isinstance(phases,int) or not 20<=phases<=1000 or
            not isinstance(c["max_cycles"],int) or not 1<=c["max_cycles"]<=200):
        raise ValueError("invalid phase controls")
    period=60/hr
    if not math.isclose(period,one["solver"]["Period"],rel_tol=0.,abs_tol=1.e-12):
        raise ValueError("0D and 1D period mismatch")
    phase=read(root/"phases.csv")
    if (phase.dtype.names[:3]!=("cycle","phase","t") or np.any(np.diff(phase["t"])<=0) or
            phase["phase"][-1]!=1.):
        raise ValueError("invalid phase time axis")
    check_channels(phase,one,z)
    bindings={str(x["node1d"]):x["node0d"] for x in c["bindings"]}
    pressures={m["name"] for m in z["modules"] if m["type"]=="Pressure"}
    if (not bindings or len(bindings)!=len(c["bindings"]) or len(bindings)!=len(pressures)
            or set(bindings.values())!=pressures):
        raise ValueError("invalid port bindings")
    pcols=list(phase.dtype.names[3:])
    method=c.get("interface_solver","newton")
    if method not in ("newton","broyden"):
        raise ValueError("unknown interface solver")
    volume1,volume0,wall,storage,resistor=phase_inventory(phase,one,z)
    cap,cap0=float(c["max_macro_dt_s"]),float(c["max_0d_dt_s"])
    if not (0.<cap<math.inf and 0.<cap0<math.inf and 0.<period<math.inf and phases>=20):
        raise ValueError("invalid clock settings")
    metrics,accepted,rejected,time_grid=ledger(root,bindings,phase,volume1,volume0,cap,cap0,method)
    metrics.update(wall_pressure_pa=wall,storage_pressure_pa=storage,resistor_flow_m3_s=resistor)
    floors={}
    with (root/"scales.csv").open(newline="") as file:
        rows=csv.reader(file)
        if next(rows,None)!=["channel","floor"]:
            raise ValueError("invalid scale header")
        for name,value in rows:
            if name in floors:raise ValueError("duplicate scale")
            floors[name]=float(value)
    if set(floors)!=set(pcols) or not all(np.isfinite(x) and x>0 for x in floors.values()):
        raise ValueError("invalid phase scaling")
    expected_floors={"p0_":133.322,"v0_":1.e-6,"q0_":1.e-6,"motion_":.01,"ppc_mmHg_":1.,
                     "a1_":1.e-8,"q1_":1.e-8,"history1_":1.e-8,"p1_":133.322}
    for name,floor in floors.items():
        if not any(name.startswith(pre) and floor==value for pre,value in expected_floors.items()):
            raise ValueError("unexpected phase channel or scale: "+name)
    cycles=len(phase)//phases
    if cycles*phases!=len(phase) or cycles<1:
        raise ValueError("incomplete phase record")
    if not np.array_equal(phase["cycle"],np.repeat(np.arange(1,cycles+1),phases)):
        raise ValueError("bad cycle identifiers")
    grid=np.tile(np.arange(1,phases+1)/phases,cycles)
    if err(phase["phase"]-grid)>1e-12 or err(phase["t"]-(phase["cycle"]-1+grid)*period)>1e-12:
        raise ValueError("bad phase alignment")
    values=np.column_stack([phase[k] for k in pcols]).reshape(cycles,phases,len(pcols))
    periodic=[]
    for a,b in zip(values[:-1],values[1:]):
        scale=np.maximum(np.array([floors[k] for k in pcols]),np.maximum(np.max(np.abs(a),axis=0),np.max(np.abs(b),axis=0)))
        e=np.max(np.abs(b-a),axis=0)/scale
        i=int(np.argmax(e));periodic.append({"worst":float(e[i]),"channel":pcols[i]})
    periodic_pass=cycle_history(root/"cycles.csv",periodic,smoke,int(c["max_cycles"]))
    limits={"clock_s":1.e-12,"global_inventory_m3":1.e-10,"1d_step_residual_m3":1.e-12,
            "0d_step_residual_m3":1.e-12,"inventory_continuity_m3":1.e-12,"port_exchange_m3":1.e-12,
            "port_work_j":1.e-9,"phase_reconstructed_inventory_m3":1.e-10,
            "wall_pressure_pa":1.e-7,"storage_pressure_pa":1.e-7,
            "port_pressure_pa":1.e-7,"resistor_flow_m3_s":1.e-12,
            "port_average_flow_m3_s":np.nextafter(1.e-9*1.e-4,math.inf).item()}
    numerical=all(metrics[key]<limit for key,limit in limits.items())
    return {"case":c["case_id"],"scope":c["scope"],"cycles":cycles,"smoke":smoke,
            "accepted_steps":accepted,"rejected_attempts":rejected,"grid":time_grid,
            "numerical_pass":numerical,"periodic_pass":periodic_pass,"metrics":metrics,
            "adjacent_cycle_errors":periodic,
            "sha256":{k:digest(root/k) for k in
                      ("case.yaml","one-d.yaml","zero-d.yaml","steps.csv","phases.csv","scales.csv","cycles.csv")},
            "pass":numerical and (smoke or periodic_pass)}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("directory",type=pathlib.Path);p.add_argument("--smoke",action="store_true")
    a=p.parse_args();report=audit(a.directory,a.smoke)
    s=json.dumps(report,indent=2,allow_nan=False)+"\n"
    (a.directory/"audit.json").write_text(s,encoding="utf-8");print(s)
    raise SystemExit(0 if report["pass"] else 1)
