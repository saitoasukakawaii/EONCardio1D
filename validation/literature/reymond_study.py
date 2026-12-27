"""Run the predeclared Reymond reconstruction, factor sweep and ablations."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import re
from pathlib import Path
import subprocess

from reymond_network import network, verify_sources
from reymond_sources import digest

RAW = ("cycles","stations","waveforms","capacitors","ledger","segments")
DRIVES = ("bounds","axis","figure4")


def cases():
    # Fixed source, geometry rule and convergence test. Cases with all three
    # mechanisms active use independent dx and dt refinements. Table 6
    # changes one switch at a time from the parabolic/elastic control.
    for mode in DRIVES:
        base = dict(drive=mode,tolerance=1.e-5,cycles=60)
        for name, dx, n in [("base",.010,800), ("time",.010,1600), ("space",.005,800),
                            ("half",.005,1600), ("fine",.0025,3200)]:
            yield f"{mode}-{name}",dict(base,dx=dx,steps=n)
        for bits in ("000","100","010","001"):
            for grid,dx,n in [("base",.01,800), ("half",.005,1600)]:
                yield f"{mode}-{grid}-{bits}",dict(base,dx=dx,steps=n,physics=bits)
        factors = dict(head=dict(junction="total_head"),midpoint=dict(split="midpoint"),
                       distal=dict(split="distal"),no_csf=dict(csf=0.),zero=dict(initial=0.),
                       linear=dict(history="linear"),normalized=dict(stiffness="normalized"),
                       relaxed=dict(stiffness="relaxed"))
        if mode!="figure4":
            # Hypothetical left responses. R2 follows or remains independent
            # of R1. Neither the amplitudes nor their ratios are calibrated.
            factors["coronary_R"]=dict(compression=[.25,.25,1.,False])
            factors["coronary_Z"]=dict(compression=[.25,.25,1.,True])
        for key, change in factors.items():
            yield f"{mode}-{key}",dict(base,**change)
    for key in ("minus_pixel","plus_pixel"):
        yield key,dict(drive=key,tolerance=1.e-5,cycles=60)


def hashes(folder):
    return {f:digest(folder/f) for f in
            ["case.json",*("results/"+name+".csv" for name in RAW)]}


def check(folder, expected, version):
    info = json.loads((folder/"run.json").read_text())
    if version!=info["executable"] or info["sha256"]!=hashes(folder):
        raise ValueError("stale run "+folder.name)
    if json.loads((folder/"case.json").read_text())!=expected:
        raise ValueError("input mismatch "+folder.name)
    return info


def rejected(folder, case, version):
    # A failed trial must not leave partial CSVs or a success receipt.
    if (folder/"run.json").exists() or any((folder/"results").glob("*")):
        raise ValueError("unexpected output for rejected trial "+folder.name)
    if json.loads((folder/"case.json").read_text())!=case:
        raise ValueError("rejected input mismatch "+folder.name)
    last=(folder/"run.log").read_text().splitlines()[-1]
    if not re.fullmatch(r"Simulation failed: Reymond cycle [1-9]\d* step [1-9]\d*: "
                        r"invalid Reymond area or compliance.*",last):
        raise ValueError("unexpected solver failure "+last)
    return dict(executable=version,message=last,
                sha256={k:digest(folder/k) for k in ("case.json","run.log")})


def run(binary, source, out, jobs, plan=cases, area_trials=(), generator=network):
    batch=list(plan())
    if not batch or len(dict(batch))!=len(batch):
        raise ValueError("empty or duplicate Reymond run names")
    version=digest(binary)
    meta=verify_sources(source)
    out.mkdir(parents=True,exist_ok=True)

    def solve(pair):
        name,options=pair
        folder=out/name
        case=generator(source,**options)
        if (folder/"run.json").is_file():
            check(folder, case, version)
            print(name,"already verified",flush=True)
            return
        folder.mkdir(exist_ok=True)
        (folder/"case.json").write_text(json.dumps(case,indent=2,allow_nan=False)+"\n")
        res=subprocess.run([binary.resolve(),"-i","case.json"],cwd=folder,stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT,text=True,timeout=1800)
        (folder/"run.log").write_text(res.stdout)
        if res.returncode==1 and name in area_trials:
            info=rejected(folder, case, version)
            print(name,"REJECTED",info["message"],flush=True)
            return name,info
        if res.returncode:
            print(name,"FAILED",res.stdout.splitlines()[-1],flush=True)
            raise RuntimeError(name+" failed\n"+res.stdout)
        if version!=digest(binary):
            raise ValueError("binary changed during sweep")
        info=dict(executable=version,sha256=hashes(folder))
        (folder/"run.json").write_text(json.dumps(info,indent=2)+"\n")
        print(name,res.stdout.splitlines()[-1],flush=True)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        failures=dict(item for item in pool.map(solve,batch) if item)
    if version!=digest(binary) or meta!=verify_sources(source):
        raise ValueError("source or binary changed during sweep")
    (out/"provenance.json").write_text(json.dumps(
        dict(executable=version,pdf=meta["pdf_sha256"],journal=meta["verified_journal_sha256"],
             input=meta["files"],cases=dict(batch),**({"rejected":failures} if failures else {})),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary",type=Path)
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--jobs",type=int,choices=range(1,5),default=1)
    run(**vars(parser.parse_args()))
