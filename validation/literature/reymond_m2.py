"""Resolution probes for a failed instantaneous Poiseuille control.

Change exactly the listed mesh/forcing inputs. Do not adjust the wall law or
silently clamp an invalid area. Report the last converged cycle separately
from deliberately short three-cycle startup traces.
"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from reymond_audit import audit, need
from reymond_network import MM, network, verify_sources
from reymond_report import code, write
from reymond_sources import digest
from reymond_study import check, rejected, run

MCA=(71,72,74,75)
SMALL=(80,82)
PROBES=MCA+SMALL


def cases():
    base=dict(drive="axis",physics="100",parabolic_area="instantaneous",
              steps=800,intervals=4,tolerance=1.e-5,cycles=60)
    for key,changes in (
            ("coarse",{}),("short",dict(cycles=3,tolerance=0.)),
            ("time",dict(steps=1600)),("no_csf",dict(csf=0.)),
            ("bounds",dict(drive="bounds")),("elastic",dict(physics="000")),
            ("steady_flux",dict(physics="110")),
            ("steady_shear",dict(physics="101")),
            ("reference",dict(parabolic_area="reference")),
            ("small",dict(ophthalmic=8)),("all",dict(intervals=8))):
        yield key,dict(base,**changes)
    for m in (4,8,16,32,64):
        yield f"conical-{m}",dict(base,friction_rule="conical",mca=m)
    yield "conical-womersley",dict(base,friction_rule="conical",physics="101")
    for scheme in ("element","nodal"):
        for m in (4,8,16,32,64):
            if scheme=="element" and m==4:
                continue
            yield f"{scheme}-{m}",dict(base,spatial=scheme,mca=m)


def probe(source, mca=None, ophthalmic=None, **opts):
    cfg=network(source,**opts)
    for v in cfg["network"]:
        i=int(v["label"][1:])
        if i in MCA and mca is not None:
            v["M"]=mca
        if i in SMALL and ophthalmic is not None:
            v["M"]=ophthalmic
        if i in PROBES and v["label"] not in cfg["solver"]["observe"]:
            cfg["solver"]["observe"].append(v["label"])
    return cfg

AREA_TRIALS={"coarse","time","small","steady_shear"}


def measurements(out,case,name):
    cfg=case["solver"]
    layout={}
    with (out/"stations.csv").open() as f:
        for row in csv.DictReader(f):
            layout[row["label"]]=int(row["station"])  # last station is a distal endpoint
    z=np.loadtxt(out/"waveforms.csv",delimiter=",",skiprows=1)
    n=cfg["steps_per_cycle"]
    z=z.reshape(n+1,-1,8)
    by_id={int(row[1]):j for j,row in enumerate(z[0])}
    for v in case["network"]:
        if int(v["label"][1:]) not in PROBES:
            continue
        station=layout[v["label"]]
        w=z[:,by_id[station]]
        need(np.all(w[:,1]==station),"wrong terminal station")
        p,q,a=w[:,2]/MM,w[:,3]*1.e6,w[:,4]
        pext=v["external_pressure"]/MM
        j=int(np.argmin(a))
        area0=np.pi*v["Rd"]**2
        yield dict(case=name,vessel=v["label"],intervals=v["M"],station=station,
                   min_tm_mmHg=p.min()-pext,min_area_ratio=a[j]/area0,step=j,
                   mean_tm_mmHg=p[:-1].mean()-pext,mean_mL_s=q[:-1].mean(),
                   peak_abs_velocity_m_s=np.max(abs(q/a))*1.e-6)


def report(source,out,destination):
    meta=verify_sources(source)
    info=json.loads((out/"provenance.json").read_text())
    need(info["input"]==meta["files"] and info["pdf"]==meta["pdf_sha256"] and
         info["journal"]==meta["verified_journal_sha256"] and info["cases"]==dict(cases()),
         "M2 study sources")
    failures=info.get("rejected",{})
    need(set(failures)<=AREA_TRIALS,"unexpected M2 rejections")
    raw,rows,ends={},[],[]
    for key,options in cases():
        case=probe(source,**options)
        if key in failures:
            need(rejected(out/key,case,info["executable"])==failures[key],"rejected M2 trial")
            continue
        raw[key]=check(out/key,case,info["executable"])["sha256"]
        path=out/key/"results"
        result=audit(path,case)
        rows.append(dict(case=key,periodic=bool(options["tolerance"]),**result.metrics))
        ends.extend(measurements(path,case,key))
    destination.mkdir(parents=True,exist_ok=True)
    tables={tag:write(destination/("m2-"+tag+".csv"),data)
            for tag,data in (("runs",rows),("endpoints",ends))}
    hashes=code()
    hashes["validation/literature/reymond_m2.py"]=digest(Path(__file__))
    summary=dict(paper_qualified=False,study=info,attempts=len(info["cases"]),run_count=len(rows),
                 periodic=sum(r["periodic"] for r in rows),cycles=sum(r["cycles"] for r in rows),
                 steps=sum(r["cycles"]*r["steps"] for r in rows),raw_sha256=raw,
                 tables_sha256=tables,code_sha256=hashes)
    (destination/"m2.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary",type=Path)
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("destination",type=Path)
    parser.add_argument("--jobs",type=int,choices=range(1,5),default=1)
    args=parser.parse_args()
    run(args.binary,args.source,args.out,args.jobs,plan=cases,area_trials=AREA_TRIALS,generator=probe)
    report(args.source,args.out,args.destination)
