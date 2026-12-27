"""Separate fixed-station study of the discretization and Table 6 controls."""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np

from reymond_audit import audit, need
from reymond_network import network, verify_sources
from reymond_report import code, EFFECTS, relative, rms, scores, write
from reymond_sources import digest
from reymond_study import check, rejected, run

DRIVES = ("bounds", "axis")
SCHEMES = ("element","nodal")
AREAS = ("reference","instantaneous")
REDUCED = ("000","100","010","001")
AREA_TRIALS = {"axis-element-4-instantaneous-100"}


def name(drive,scheme,m,area="reference",flags="111"):
    key=f"{drive}-{scheme}-{m}"
    return key if flags=="111" else f"{key}-{area}-{flags}"


def cases():
    # With both closures unsteady there is no parabolic area to vary.
    for drive,scheme,m in itertools.product(DRIVES,SCHEMES,(4,8,16)):
        base=dict(drive=drive,spatial=scheme,intervals=m,steps=800,tolerance=1.e-5,cycles=60)
        yield name(drive,scheme,m),base
        if m==16:
            continue
        for area,flags in itertools.product(AREAS,REDUCED):
            yield name(drive,scheme,m,area,flags),dict(base,physics=flags,parabolic_area=area)


def contrasts(data,meta):
    for drive,scheme,m,area in itertools.product(DRIVES,SCHEMES,(4,8),AREAS):
        ctl=name(drive,scheme,m,area,"000")
        for flags,values in meta["effects"].items():
            key=name(drive,scheme,m,area,flags)
            if key not in data:
                continue  # Rejected steps have no RMS and are listed separately.
            for signal,target in zip(EFFECTS,values,strict=True):
                d=rms(data[key].extras[signal]-data[ctl].extras[signal])
                yield dict(drive=drive,scheme=scheme,intervals=m,area=area,flags=flags,
                           signal=signal,case=key,control=ctl,RMS=d,paper_RMS=target,delta=d-target)


def refinements(data):
    for drive in DRIVES:
        pairs=[(name(drive,"nodal",m),name(drive,"element",m)) for m in (4,8,16)]
        pairs.extend((name(drive,scheme,m),name(drive,scheme,2*m))
                     for scheme,m in itertools.product(SCHEMES,(4,8)))
        for key,ref in pairs:
            for tag,y in data[key].signals.items():
                truth=data[ref].signals[tag]
                yield dict(case=key,reference=ref,panel=tag,L2_pct=relative(y,truth),
                           RMSE=rms(y-truth),mean_delta=float(np.mean(y-truth)),
                           max_abs=float(np.max(np.abs(y-truth))))


def report(source,out,destination):
    meta=verify_sources(source)
    info=json.loads((out/"provenance.json").read_text())
    need(info["input"]==meta["files"] and info["pdf"]==meta["pdf_sha256"] and
         info["journal"]==meta["verified_journal_sha256"] and info["cases"]==dict(cases()),
         "method sources")
    failures=info.get("rejected",{})
    need(set(failures)<=AREA_TRIALS,"unexpected solver rejections")
    data,raw={},{}
    for key,options in cases():
        case=network(source,**options)
        if key in failures:
            need(rejected(out/key,case,info["executable"])==failures[key],"rejected trial")
            continue
        record=check(out/key,case,info["executable"])
        raw[key]=record["sha256"]
        data[key]=audit(out/key/"results",case)
        print(key,"checked",flush=True)
    rows=[dict(case=key,**r.metrics) for key,r in data.items()]
    destination.mkdir(parents=True,exist_ok=True)
    tables={}
    for tag,content in (("runs",rows),("sites",scores(data,source,meta)),
                        ("grids",refinements(data)),("effects",contrasts(data,meta))):
        tables[tag]=write(destination/("methods-"+tag+".csv"),content)
    hashes=code()
    hashes["validation/literature/reymond_methods.py"]=digest(Path(__file__))
    summary=dict(paper_qualified=False,study=info,attempts=len(info["cases"]),run_count=len(rows),
                 cycles=sum(r["cycles"] for r in rows),steps=sum(r["cycles"]*r["steps"] for r in rows),
                 raw_sha256=raw,tables_sha256=tables,code_sha256=hashes)
    (destination/"methods.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary",type=Path)
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("destination",type=Path)
    parser.add_argument("--jobs",type=int,choices=range(1,5),default=1)
    args=parser.parse_args()
    run(args.binary,args.source,args.out,args.jobs,plan=cases,area_trials=AREA_TRIALS)
    report(args.source,args.out,args.destination)
