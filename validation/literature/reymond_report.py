"""Score only declared Reymond runs. No optimization, time shifts or scaling."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from reymond_audit import audit, need
from reymond_network import network, verify_sources
from reymond_sources import digest, SITES
from reymond_spectral import check_sites
from reymond_study import cases, check, DRIVES

EFFECTS = ["v18_p","v18_q","v42_p","v42_q","v70_p","v70_q"]


def rms(y):
    return float(np.sqrt(np.mean(y*y)))


def relative(y, ref):
    return 100.*rms(y-ref)/rms(ref)


def sample(y, n):
    need(len(y)>=n and len(y)%n==0,"non-nested sampling")
    return y[::len(y)//n]


def scores(runs, source, meta):
    ref=np.loadtxt(source/"panels.csv",delimiter=",",skiprows=1)
    need(ref.shape==(800,13) and np.allclose(ref[:,0],np.arange(800)*.001,atol=1.e-14,rtol=0.),
         "target clock")
    for name,run in runs.items():
        for column,(tag,(key,id_,loc)) in enumerate(SITES.items(),1):
            if tag not in run.signals:
                need(tag=="4A" and name.startswith("figure4-"),"missing probe")
                continue
            y=sample(run.signals[tag],800)
            target=ref[:,column]
            # Tables 4 and 5 are compared at native temporal resolution.
            x=run.signals[tag]
            table=meta["panels"][tag]["model"]
            correlation=float(np.corrcoef(y,target)[0,1])
            need(np.isfinite(correlation),"constant observation")
            yield dict(case=name,panel=tag,quantity=key,vessel=id_,fraction=loc,
                       max=float(x.max()),min=float(x.min()),mean=float(x.mean()),
                       range=float(np.ptp(x)),minus_table_max=x.max()-table[0],
                       minus_table_min=x.min()-table[1],minus_table_mean=x.mean()-table[2],
                       minus_table_pp=np.ptp(x)-table[3] if key=="P" else "",
                       figure_RMSE=rms(y-target),figure_L2_pct=relative(y,target),
                       figure_centered_RMSE=float(np.std(y-target)),figure_r=correlation)


def grids(runs):
    for mode in DRIVES:
        for a,b in (("base","time"),("base","space"),("time","half"),("space","half"),
                    ("base","half"),("half","fine"),("base","fine")):
            lhs,rhs=runs[f"{mode}-{a}"],runs[f"{mode}-{b}"]
            for tag,y in lhs.signals.items():
                ref=sample(rhs.signals[tag],len(y))
                yield dict(drive=mode,test=a,reference=b,panel=tag,quantity=SITES[tag][0],
                           L2_pct=relative(y,ref),RMSE=rms(y-ref),mean_delta=float(np.mean(y-ref)),
                           max_abs=float(np.max(np.abs(y-ref))))


def effects(runs,meta):
    for mode in DRIVES:
        for grid in ("base","half"):
            base=f"{mode}-{grid}"
            control=runs[base+"-000"]
            for flags,values in meta["effects"].items():
                run=runs[base if flags=="111" else base+"-"+flags]
                for key,ref in zip(EFFECTS,values,strict=True):
                    y=run.extras[key]
                    d=rms(y-control.extras[key])
                    yield dict(drive=mode,grid=grid,creep=flags[0],shear=flags[1],convection=flags[2],
                               signal=key,RMS=d,paper_RMS=ref,delta=d-ref)


def variants(runs):
    for name,run in runs.items():
        drive=name.split("-")[0] if "-" in name else "axis"
        for tag,x in run.signals.items():
            baseline=runs[drive+"-base"].signals[tag]
            y=sample(x,len(baseline))
            yield dict(case=name,reference=drive+"-base",panel=tag,L2_pct=relative(y,baseline),
                       RMSE=rms(y-baseline),mean_delta=float(np.mean(y-baseline)))


def write(path, rows):
    rows=list(rows)
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return digest(path)

def code():
    base=Path(__file__).resolve().parents[2]
    return {name:digest(base/name) for name in [
        "Reymond.cpp","ReymondRun.cpp","ReymondNodal.hpp","PressureAssembly.hpp","PressureRun.hpp",
        *("include/eoncardio1d/"+name+".hpp" for name in
          ("Reymond","ReymondFlow","ReymondWall","ReymondHeart","WomersleyMomentum")),
        *("validation/literature/reymond_"+name+".py" for name in
          ("sources","network","study","audit","spectral","report"))]}


def collect(source,out,provenance,raw,spectral):
    data={}
    for name,options in cases():
        case=network(source,**options)
        record=check(out/name,case,provenance["executable"])
        raw[name]=record["sha256"]
        path=out/name/"results"
        data[name]=audit(path,case)
        if name.rsplit("-",1)[-1] in ("base","half","fine","linear"):
            spectral.extend(dict(case=name,**row) for row in check_sites(case,path))
        print(name,"checked",flush=True)
    return data


def summarize(source,out,destination):
    meta=verify_sources(source)
    info=json.loads((out/"provenance.json").read_text())
    need(info["input"]==meta["files"] and info["pdf"]==meta["pdf_sha256"] and
         info["journal"]==meta["verified_journal_sha256"] and info["cases"]==dict(cases()),
         "source versions")
    spectral=[]
    raw={}
    runs=collect(source,out,info,raw,spectral)
    rows=[dict(case=name,**r.metrics) for name,r in runs.items()]
    destination.mkdir(parents=True,exist_ok=True)
    tables={}
    for name,content in (("runs",rows),("sites",scores(runs,source,meta)),("grids",grids(runs)),
                         ("effects",effects(runs,meta)),("sensitivity",variants(runs)),
                         ("spectral",spectral)):
        tables[name]=write(destination/(name+".csv"),content)
    summary=dict(paper_qualified=False,source=meta,
                 study=info,run_count=len(rows),cycles=sum(r["cycles"] for r in rows),
                 steps=sum(r["cycles"]*r["steps"] for r in rows),raw_sha256=raw,
                 tables_sha256=tables,code_sha256=code())
    (destination/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source",type=Path)
    cli.add_argument("out",type=Path)
    cli.add_argument("destination",type=Path)
    summarize(**vars(cli.parse_args()))
