"""Test whole-field stopping against periodic Bessel and wall transfer functions."""

import argparse
import itertools
import json
from pathlib import Path

from reymond_audit import audit, need, rows
from reymond_network import network, verify_sources
from reymond_report import code, write
from reymond_sources import digest
from reymond_spectral import check_sites
from reymond_study import check, run, DRIVES


def cases():
    # Fix the geometry throughout. Only the time step and stopping rule vary.
    for drive,n,order in itertools.product(DRIVES,(800,1600,3200),(6,9)):
        yield f"{drive}-{n}-{order}",dict(drive=drive,steps=n,dx=.01,cycles=80,
                                           tolerance=1.e-5,field_tolerance=10.**(-order))


def report(source,out,destination):
    meta=verify_sources(source)
    info=json.loads((out/"provenance.json").read_text())
    need(info["input"]==meta["files"] and info["pdf"]==meta["pdf_sha256"] and
         info["journal"]==meta["verified_journal_sha256"] and info["cases"]==dict(cases()),
         "field study sources")
    raw,metrics,spectral={},[],[]
    for key,options in cases():
        case=network(source,**options)
        raw[key]=check(out/key,case,info["executable"])["sha256"]
        path=out/key/"results"
        result=audit(path,case)
        log=rows(path/"cycles.csv")
        good=[max(float(row[k]) for k in ("p_peak_change","q_peak_change"))<options["tolerance"]
              for row in log[1:]]
        first=next(j for j in range(5,len(log)+1) if good[j-3] and good[j-2])
        final={k:float(log[-1][k]) for k in ("area_peak_change","stress_peak_change","flux_peak_change")}
        entries=list(check_sites(case,path))
        spectral.extend(dict(case=key,**e) for e in entries)
        errors={k:max(e[k] for e in entries) for k in ("integral_u2_pct","shear_pct","creep_pct")}
        metrics.append(dict(case=key,field_tolerance=options["field_tolerance"],pq_cycles=first,
                            **result.metrics,**final,**errors))
        print(key,first,len(log),errors,flush=True)
    destination.mkdir(parents=True,exist_ok=True)
    tables={k:write(destination/("fields-"+k+".csv"),v)
            for k,v in (("runs",metrics),("spectral",spectral))}
    hashes=code()
    hashes["validation/literature/reymond_fields.py"]=digest(Path(__file__))
    summary=dict(paper_qualified=False,study=info,run_count=len(metrics),
                 cycles=sum(r["cycles"] for r in metrics),
                 steps=sum(r["cycles"]*r["steps"] for r in metrics),raw_sha256=raw,
                 tables_sha256=tables,code_sha256=hashes)
    (destination/"fields.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary",type=Path)
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("destination",type=Path)
    parser.add_argument("--jobs",type=int,choices=range(1,5),default=1)
    args=parser.parse_args()
    run(args.binary,args.source,args.out,args.jobs,plan=cases)
    report(args.source,args.out,args.destination)
