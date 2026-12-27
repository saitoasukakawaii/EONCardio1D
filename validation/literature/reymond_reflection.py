"""Check published impedance ratios and single-parent reflection constraints."""

import argparse
from collections import defaultdict
import itertools
import json
import math
from pathlib import Path

import numpy as np

from reymond_audit import audit, need
from reymond_network import MM, network, RHO, verify_sources
from reymond_report import code, relative, rms, write
from reymond_sources import digest
from reymond_study import check, run


def admittance(v, side, sign=0):
    # Independent half-digit perturbations, not confidence limits.
    r=v[side]+sign*.000025
    return math.pi*r*r*math.sqrt((v["D"]+sign*5.e-6/MM)/RHO)


def junctions(segments):
    up,down=defaultdict(list),defaultdict(list)
    for v in segments:
        up[v["tn"]].append(v)
        down[v["sn"]].append(v)
    for node in sorted(up.keys() & down.keys()):
        if len(up[node])==1 and len(down[node])>=2:
            yield node,up[node][0],down[node]


def coefficient(parent,daughters,sign=0):
    y=admittance(parent,"Rd",sign)
    z=sum(admittance(v,"Rp",-sign) for v in daughters)
    return (y-z)/(y+z)


def area_factor(g,target):
    # (Yp-s*Yd)/(Yp+s*Yd)=target
    return (1.+g)*(1.-target)/((1.-g)*(1.+target))


def branches(segments):
    for node,parent,daughters in junctions(segments):
        g=coefficient(parent,daughters)
        desired=max(-.0999,min(.0999,g))
        yield dict(node=node,parent=parent["label"],children=" ".join(v["label"] for v in daughters),
                   gamma=g,minimum=coefficient(parent,daughters,-1),maximum=coefficient(parent,daughters,1),
                   target=desired,area_factor=area_factor(g,desired),matched_factor=area_factor(g,0.))


def ratios(segments):
    for v in segments:
        if "wk3" not in v:
            continue
        w=v["wk3"]
        total=w["Z"]+w["R"]
        def ratio(t):
            r=(1.-t)*v["Rp"]+t*v["Rd"]
            return math.sqrt(RHO/v["D"])/(math.pi*r*r*total)
        yield dict(label=v["label"],proximal=ratio(0.),midpoint=ratio(.5),distal=ratio(1.))


def diagnostic(source,adjustment,**options):
    case=network(source,**options)
    need(adjustment in ("printed","limit","match","split","limit_split"),"area setting")
    clip=adjustment in ("split","limit_split")
    if adjustment in ("limit","match","limit_split"):
        for _,parent,daughters in junctions(case["network"]):
            g=coefficient(parent,daughters)
            desired=0. if adjustment=="match" else max(-.0999,min(.0999,g))
            k=math.sqrt(area_factor(g,desired))
            for v in daughters:
                v["Rp"]*=k
            need(abs(coefficient(parent,daughters)-desired)<1.e-13,"junction adjustment")
    for v in case["network"]:
        if "wk3" not in v:
            continue
        w=v["wk3"]
        total=w["Z"]+w["R"]
        z=math.sqrt(RHO/v["D"])/(math.pi*v["Rp"]**2)
        if clip:
            z=min(.4*total,max(.05*total,z))
        need(0.<z<total,"nonpassive split")
        w.update(Z=z,R=total-z)
    return case


def cases():
    for drive,setting in itertools.product(("bounds","axis"),
                                            ("printed","limit","match","split","limit_split")):
        yield drive+"-"+setting,dict(drive=drive,adjustment=setting,tolerance=1.e-5,cycles=60)

def report(source,out,destination):
    meta=verify_sources(source)
    info=json.loads((out/"provenance.json").read_text())
    need(info["input"]==meta["files"] and info["pdf"]==meta["pdf_sha256"] and
         info["journal"]==meta["verified_journal_sha256"] and info["cases"]==dict(cases()),
         "reflection sources")
    data,raw,rows,delta={}, {}, [], []
    for key,options in cases():
        case=diagnostic(source,**options)
        raw[key]=check(out/key,case,info["executable"])["sha256"]
        result=data[key]=audit(out/key/"results",case)
        ref=options["drive"]+"-printed"
        for tag,y in result.signals.items():
            truth=data[ref].signals[tag]
            delta.append(dict(case=key,panel=tag,reference=ref,L2_pct=relative(y,truth),
                              RMSE=rms(y-truth),mean=float(np.mean(y)),
                              mean_delta=float(np.mean(y-truth)),max_abs=float(np.max(np.abs(y-truth)))))
        vessels=case["network"]
        rows.append(dict(case=key,max_abs_gamma=max(abs(r["gamma"]) for r in branches(vessels)),
                         **result.metrics))
    printed=network(source)["network"]
    destination.mkdir(parents=True,exist_ok=True)
    tables={k:write(destination/("reflection-"+k+".csv"),v) for k,v in (
        ("branches",branches(printed)),("loads",ratios(printed)),("runs",rows),("sites",delta))}
    hashes=code()
    hashes["validation/literature/reymond_reflection.py"]=digest(Path(__file__))
    summary=dict(paper_qualified=False,study=info,run_count=len(rows),
                 cycles=sum(r["cycles"] for r in rows),steps=sum(r["cycles"]*r["steps"] for r in rows),
                 raw_sha256=raw,tables_sha256=tables,code_sha256=hashes)
    (destination/"reflection.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary",type=Path)
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("destination",type=Path)
    parser.add_argument("--jobs",type=int,choices=range(1,5),default=1)
    args=parser.parse_args()
    run(args.binary,args.source,args.out,args.jobs,plan=cases,generator=diagnostic)
    report(args.source,args.out,args.destination)
