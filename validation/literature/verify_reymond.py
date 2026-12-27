"""Verify the checked-in Reymond inventories without PDFs or raw waveforms.

Use --current to check each recorded implementation against the working tree.
Historical evidence remains identifiable after later changes to the solver.
"""

import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import re

HERE=Path(__file__).resolve().parent
DIRECTORY=HERE/"reymond-results"
QUANTITIES=("p_change","q_change")
RAW={"case.json",*("results/"+k+".csv" for k in
                   ("cycles","stations","waveforms","capacitors","ledger","segments"))}
TABLES={
    "summary":{"runs","sites","grids","effects","sensitivity","spectral"},
    "methods":{"runs","sites","grids","effects"},
    "m2":{"runs","endpoints"},
    "fields":{"runs","spectral"},
    "reflection":{"runs","branches","loads","sites"},
}


def need(ok,message):
    if not ok:
        raise ValueError(message)


def valid_hash(x):
    return isinstance(x,str) and bool(re.fullmatch("[0-9a-f]{64}",x))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def keyed(rows,fields):
    return [tuple(r[k] for k in fields) for r in rows]


def unique(rows,fields):
    keys=keyed(rows,fields)
    need(len(keys)==len(set(keys)),"repeated series "+str(fields))
    return set(keys)


def verify_set(folder,name,current):
    record=json.loads((folder/(name+".json")).read_text())
    info=record["study"]
    need(record["paper_qualified"] is False,"unsupported equivalence claim")
    need(all(valid_hash(info[k]) for k in ("executable","pdf","journal")),"unbound source")
    need(set(info["input"])=={"axis.csv","elastance.csv","panels.csv","table2.csv"} and
         all(map(valid_hash,info["input"].values())),"input inventory")
    need(set(record["tables_sha256"])==TABLES[name],"table set "+name)
    prefix="" if name=="summary" else name+"-"
    data={}
    for tag,h in record["tables_sha256"].items():
        path=folder/(prefix+tag+".csv")
        need(h==digest(path),"table checksum "+path.name)
        with path.open() as f:
            values=data[tag]=list(csv.DictReader(f))
            need(values and all(None not in row and None not in row.values() for row in values),
                 "empty or malformed table "+path.name)
    sources=record["code_sha256"]
    core={"Reymond.cpp","ReymondRun.cpp","ReymondNodal.hpp","PressureAssembly.hpp",
          "PressureRun.hpp","include/eoncardio1d/Reymond.hpp","include/eoncardio1d/ReymondFlow.hpp",
          "include/eoncardio1d/ReymondWall.hpp","include/eoncardio1d/ReymondHeart.hpp",
          "include/eoncardio1d/WomersleyMomentum.hpp"}
    core.update("validation/literature/reymond_"+k+".py" for k in
                ("sources","network","study","audit","spectral","report"))
    if name!="summary":
        core.add("validation/literature/reymond_"+name+".py")
    need(set(sources)==core and all(map(valid_hash,sources.values())),"implementation inventory")
    if current:
        for path,h in sources.items():
            need(digest(HERE.parents[1]/path)==h,"changed since run "+path)
    runs=data["runs"]
    done=set(r["case"] for r in runs)
    failures=info.get("rejected",{})
    need(len(runs)==len(done)==record["run_count"] and done==set(record["raw_sha256"]),
         "duplicate or missing result")
    need(not done.intersection(failures) and done.union(failures)==set(info["cases"]),
         "undeclared or unaccounted case")
    need(len(info["cases"])==record.get("attempts",len(runs)),"attempt count")
    for key,entry in failures.items():
        need(entry["executable"]==info["executable"] and set(entry["sha256"])=={"run.log","case.json"}
             and all(map(valid_hash,entry["sha256"].values())) and "invalid Reymond area" in entry["message"],
             "rejection evidence "+key)
    for h in record["raw_sha256"].values():
        need(set(h)==RAW and all(map(valid_hash,h.values())),"raw file inventory")
    need(sum(int(r["cycles"]) for r in runs)==record["cycles"] and
         sum(int(r["cycles"])*int(r["steps"]) for r in runs)==record["steps"],"time inventory")
    for tag,values in data.items():
        if "case" in values[0]:
            need({r["case"] for r in values}<=done,"scored missing case "+tag)
    for r in runs:
        key=r["case"]
        options=info["cases"][key]
        n=int(r["cycles"])
        need(0<n<=options["cycles"] and int(r["steps"])==options.get("steps",800),"run length")
        if options["tolerance"]:
            need(max(float(r[k]) for k in QUANTITIES)<options["tolerance"] and
                 min(float(r[k]) for k in QUANTITIES)>=0.,"P/Q change "+key)
        else:
            need(n==options["cycles"],"fixed run length")
        if name=="fields":
            need(3<=int(r["pq_cycles"])<=n and all(0.<=float(r[k])<options["field_tolerance"]
                 for k in ("area_peak_change","stress_peak_change","flux_peak_change")),
                 "field stopping "+key)
        for k,limit in dict(rate_m3_s=5.e-14,segment_m3=2.e-15,junction_m3=2.e-15,
                            momentum_Pa=2.e-8,inventory_m3_s=5.e-15).items():
            need(0.<=float(r[k])<=limit,"inventory or momentum "+key)
        need(0.<float(r["min_area_ratio"])<=1.,"area "+key)
    return record,data

def verify(folder=DIRECTORY,current=False):
    sets={k:verify_set(folder,k,current) for k in TABLES}
    main,tables=sets["summary"]
    master=main["study"]
    need(master["pdf"]==main["source"]["pdf_sha256"] and
         master["journal"]==main["source"]["verified_journal_sha256"] and
         master["input"]==main["source"]["files"],"source cross-check")
    panels=set(main["source"]["panels"])
    need(len(panels)==12 and "4A" in panels,"expected 12 panels")
    for name,(record,items) in sets.items():
        need(all(record["study"][k]==master[k] for k in ("input","pdf","journal","executable")),
             "mixed experiment sources "+name)
        need(main["code_sha256"].items()<=record["code_sha256"].items(),"mixed implementations")
        if "sites" in items:
            expected={(key,p) for key in record["raw_sha256"] for p in panels
                      if not (p=="4A" and key.startswith("figure4-"))}
            need(unique(items["sites"],("case","panel"))==expected,"probe coverage")
        if "spectral" in items:
            unique(items["spectral"],("case","label","fraction"))
            need(all(math.isfinite(float(r[k])) and float(r[k])>=0 for r in items["spectral"]
                     for k in ("shear_pct","integral_u2_pct","creep_pct")),"spectral error")
    methods,mdata=sets["methods"]
    for row in mdata["effects"]:
        need(row["control"] in methods["raw_sha256"],"missing control")
    unique(mdata["effects"],("drive","scheme","intervals","area","flags","signal"))
    need(len(mdata["effects"])==384-6*len(methods["study"].get("rejected",{})),
         "unscored mechanism without a recorded failure")
    local,m2=sets["m2"]
    need(sum(r["periodic"]=="True" for r in m2["runs"])==local["periodic"] and
         unique(m2["endpoints"],("case","vessel"))==set(itertools.product(
            local["raw_sha256"],("v71","v72","v74","v75","v80","v82"))),"M2 coverage")
    reflection,rd=sets["reflection"]
    need(len(unique(rd["branches"],("node",)))==48 and len(unique(rd["loads"],("label",)))==47,
         "reflection network counts")
    for drive in ("bounds","axis"):
        need(reflection["raw_sha256"][drive+"-printed"]==main["raw_sha256"][drive+"-base"],
             "printed control must match the corresponding full run")
    need(len(tables["effects"])==144 and len(tables["spectral"])==180 and
         len(sets["fields"][1]["spectral"])==270,"primary or whole-field coverage")
    totals={k:sum(report[k] for report,_ in sets.values()) for k in ("run_count","cycles","steps")}
    totals["rejected"]=sum(len(report["study"].get("rejected",{})) for report,_ in sets.values())
    totals["fixed"]=sum(r["periodic"]=="False" for r in m2["runs"])
    return totals


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--current",action="store_true")
    parser.add_argument("--folder",type=Path,default=DIRECTORY)
    print(json.dumps(verify(**vars(parser.parse_args())),indent=2))
