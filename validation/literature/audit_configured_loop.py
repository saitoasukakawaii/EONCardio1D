#!/usr/bin/env python3
"""Audit accepted native exchange and all sampled phase states independently."""
import argparse
import hashlib
import json
import pathlib
import numpy as np
import yaml

def read(path):
    x=np.genfromtxt(path,names=True,delimiter=",",deletechars="",replace_space=" ")
    if x.ndim!=1 or len(x)==0 or not all(np.isfinite(x[k]).all() for k in x.dtype.names):
        raise ValueError("invalid numeric evidence: "+str(path))
    return x

def audit(root,smoke):
    c=yaml.safe_load((root/"case.yaml").read_text())
    z=yaml.safe_load((root/"zero-d.yaml").read_text())
    one=yaml.safe_load((root/"one-d.yaml").read_text())
    period=60/float(z["hr"]);phases=int(c["phases"])
    step=read(root/"steps.csv");phase=read(root/"phases.csv")
    ids=[str(x["node1d"]) for x in c["bindings"]]
    if len(set(ids))!=len(ids) or not ids:
        raise ValueError("invalid port bindings")
    if step["t0"][0]!=0 or np.any(step["dt"]<=0) or np.any(step["t1"]<=step["t0"]):
        raise ValueError("invalid accepted times")
    err=lambda v:float(np.max(np.abs(v)))
    clock=max(err(step["t1"]-step["t0"]-step["dt"]),
              err(step["t0"][1:]-step["t1"][:-1]))
    v1=np.column_stack([step["dv1_"+k] for k in ids])
    v0=np.column_stack([step["dv0_"+k] for k in ids])
    p=np.column_stack([step["p_"+k] for k in ids])
    w1=np.column_stack([step["w1_"+k] for k in ids])
    w0=np.column_stack([step["w0_"+k] for k in ids])
    iv=step["v1_before"][0]+step["v0_before"][0]
    dv1=step["v1_after"]-step["v1_before"]
    dv0=step["v0_after"]-step["v0_before"]
    mass=max(err(step["v1_after"]+step["v0_after"]-iv),
             err(step["v1_before"]+step["v0_before"]-iv))
    local1=err(dv1+np.sum(v1,axis=1));local0=err(dv0-np.sum(v0,axis=1))
    inventory_cont=max(err(step["v1_before"][1:]-step["v1_after"][:-1]),
                       err(step["v0_before"][1:]-step["v0_after"][:-1]))
    flux=err(v1-v0);work=max(err(w1-w0),err(w1-p*v1),err(w0-p*v0))
    # Reconstruct accepted phase-state inventory from exported cell areas
    # and 0D storage states. Never infer vessel length from output spacing.
    pcols=list(phase.dtype.names[3:])
    volume1=np.zeros(len(phase));volume0=np.zeros(len(phase))
    for v in one["network"]:
        area_names=[f"a1_{v['label']}_{i}" for i in range(v["M"])]
        area=np.column_stack([phase[k] for k in area_names])
        if np.any(area<=0):raise ValueError("nonpositive cell area")
        volume1+=np.sum(area,axis=1)*v["L"]/v["M"]
    for k in pcols:
        if k.startswith("v0_"):volume0+=phase[k]
    inv_sample=err(volume0+volume1-iv)
    ix=np.searchsorted(step["t1"],phase["t"])
    if np.any(ix>=len(step)) or err(step["t1"][ix]-phase["t"])>1e-12:
        raise ValueError("phase sample does not match an accepted endpoint")
    inv_sample=max(inv_sample,err(volume1-step["v1_after"][ix]),err(volume0-step["v0_after"][ix]))
    floors={}
    import csv
    with (root/"scales.csv").open(newline="") as file:
        for row in csv.DictReader(file):
            if row["channel"] in floors:raise ValueError("duplicate scale")
            floors[row["channel"]]=float(row["floor"])
    if set(floors)!=set(pcols) or not all(np.isfinite(x) and x>0 for x in floors.values()):
        raise ValueError("invalid phase scaling")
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
    periodic_pass=cycles>=5 and len(periodic)>=2 and max(x["worst"] for x in periodic[-2:])<1e-3
    metrics={"clock_s":clock,"global_inventory_m3":mass,"1d_step_residual_m3":local1,
             "0d_step_residual_m3":local0,"inventory_continuity_m3":inventory_cont,
             "port_exchange_m3":flux,"port_work_j":work,"phase_reconstructed_inventory_m3":inv_sample}
    numerical=(clock<1e-12 and mass<1e-10 and max(local0,local1,inventory_cont,flux)<1e-12
               and work<1e-9 and inv_sample<1e-10)
    if smoke and cycles!=1:raise ValueError("smoke case must run exactly one cycle")
    return {"case":c["case_id"],"scope":c["scope"],"cycles":cycles,"smoke":smoke,
            "numerical_pass":numerical,"periodic_pass":periodic_pass,"metrics":metrics,
            "adjacent_cycle_errors":periodic,
            "sha256":{k:hashlib.sha256((root/k).read_bytes()).hexdigest() for k in
                      ("case.yaml","one-d.yaml","zero-d.yaml","steps.csv","phases.csv","scales.csv","cycles.csv")},
            "pass":numerical and (smoke or periodic_pass)}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("directory",type=pathlib.Path);p.add_argument("--smoke",action="store_true")
    a=p.parse_args();report=audit(a.directory,a.smoke)
    s=json.dumps(report,indent=2,allow_nan=False)+"\n"
    (a.directory/"audit.json").write_text(s,encoding="utf-8");print(s)
    raise SystemExit(0 if report["pass"] else 1)
