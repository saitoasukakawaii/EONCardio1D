"""Generate SI input for a local Reymond reconstruction, without phase or parameter fits."""

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

from reymond_sources import SITES, SHA256, JOURNAL_SHA256, URL, digest

MM = 133.322368
RHO = 1050.
PERIOD = .8
SOURCE = {
    "axis.csv": "787536fe33e0072e9fee26c0072d430e5b3202b89a53de836fb0db0e54d88cc0",
    "elastance.csv": "bb5cd32c3f9e6129fa518bd6bf6b63bca28e8f030a363097efeb281fc4a79cf5",
    "panels.csv": "0a2570c26513f7212a8691490dcf0167c89534a8211bb4bedf60017600614eee",
    "table2.csv": "ea5804e290cfc950312aadfd27eea9d2509c9ad0e127fd6887b9b27d4914ab92",
}
# Fig. 2A–D. Node labels default to the segment ending there. Four additional
# connections are needed for the two vertebrals and the three communicating
# arteries. Orientation sets the sign of Q and never constrains its direction.
BRANCHES = {
    0: (1,), 1: (95, 96, 97), 97: (98, 99), 95: (2, 3),
    2: (14, 15), 14: (18, 19), 3: (4, 5),
    4: (6, 7), 7: (8, 9), 9: (10, 11),
    19: (20, 21), 21: (22, 23), 23: (24, 25),
    18: (26, 27), 27: (28, 29), 29: (30, 31), 30: (32, 33),
    28: (34, 35), 35: (36, 37), 37: (38, 39), 39: (40, 41),
    41: (42, 43), 42: (50, 51), 43: (44, 45), 50: (52, 53), 44: (46, 47),
    46: (48, 49), 52: (54, 55),
    5: (12, 13), 15: (16, 17), 13: (83, 84), 17: (85, 86),
    83: (87, 88), 85: (89, 90), 87: (91, 92), 89: (93, 94),
    6: (56,), 56: (57, 58, 59), 59: (60, 61), 60: (64,), 61: (65,),
    12: (79, 80), 16: (81, 82), 79: (62, 66), 81: (63, 67),
    66: (100, 101), 67: (102, 103), 101: (68, 70), 103: (69, 73),
    70: (71, 72), 73: (74, 75), 68: (76, 77), 69: (78,),
}
END = {20: 6, 62: 60, 63: 61, 77: 69}
BRAIN = set(range(56, 83)) | set(range(100, 104))
MONITOR = {v for _, v, _ in SITES.values()} | {
    1, 15, 16, 20, 22, 27, 39, 43, 52, 56, 62, 63, 73, 77, 89, 96, 97, 98, 99
}


def verify_sources(folder):
    meta = json.loads((folder/"sources.json").read_text())
    scalar = {k:{j:r[j] for j in ("measured","model","site")} for k,r in meta["panels"].items()}
    data = json.dumps([meta["effects"],scalar],sort_keys=True).encode()
    if hashlib.sha256(data).hexdigest()!="2c72a0d20e89d6d6ede3357d8dcc2113f1a89f2e927fbd6c18230e7e4a53df5c":
        raise ValueError("Reymond targets mismatch")
    if (meta["source"]!=URL or meta["verified_journal_sha256"] not in (None,JOURNAL_SHA256)
            or meta["pdf_sha256"] != SHA256 or meta["files"] != SOURCE
            or any(digest(folder/name) != h for name, h in SOURCE.items())):
        raise ValueError("Reymond source mismatch")
    return meta


def network(folder, dx=.01, steps=800, cycles=40, tolerance=.0005, physics="111",
            split="proximal", csf=15., compression=None, initial=1., stiffness="literal",
            drive="bounds", junction="pressure", history="quadratic", spatial="element",
            intervals=None, parabolic_area="reference", field_tolerance=0., friction_rule="trapezoid"):
    verify_sources(folder)
    if (not math.isfinite(dx) or dx<=0 or not 2<=steps<=1000000 or not 1<=cycles<=100000
            or not math.isfinite(field_tolerance) or field_tolerance<0.
            or spatial not in ("element","nodal") or parabolic_area not in ("reference","instantaneous")
            or drive not in ("bounds","axis","minus_pixel","plus_pixel","figure4")
            or not isinstance(physics,str) or len(physics)!=3 or not set(physics)<={"0", "1"}
            or not math.isfinite(csf) or not math.isfinite(initial)
            or not math.isfinite(tolerance) or tolerance<0. or (tolerance>0. and cycles<3)
            or friction_rule not in ("trapezoid","conical")
            or (friction_rule=="conical" and (spatial!="element" or physics[1]!="0"
                                               or parabolic_area!="instantaneous"))
            or (intervals is not None and (type(intervals)!=int or intervals<2 or intervals%2))
            or (spatial=="nodal" and intervals is not None and intervals<4)
            or split not in ("proximal","midpoint","distal") or junction not in ("pressure","total_head")
            or history not in ("linear","quadratic") or stiffness not in ("literal", "normalized", "relaxed")):
        raise ValueError("invalid Reymond study settings")
    def resolution(length):
        if intervals is not None:
            return intervals
        return max(4 if spatial=="nodal" else 2,2*math.ceil(length/(2*dx)-1.e-12))

    parents = {i: n for n, ids in BRANCHES.items() for i in ids}
    if len(parents)!=103 or sum(map(len,BRANCHES.values()))!=103:
        raise ValueError("Fig. 2 topology")
    with (folder/"table2.csv").open() as f:
        reader = csv.reader(f)
        next(reader)
        rows = {int(z[0]): list(map(float,z[1:])) for z in reader}
    vessels = []
    for i, (length,d1,d2,d,a,r,c) in rows.items():
        # Linear radius taper, exact lengths and even element counts for probes.
        length *= .001
        rp, rd = d1*.0005, d2*.0005
        D = d*.001/MM
        count = resolution(length)
        coefficient = D
        if stiffness!="literal":
            coefficient /= .4+5./(1.+(80./30.)**2)
        if stiffness=="relaxed" and physics[0]=="1":
            coefficient /= 1.+a*math.log(.41/.00081)
        v = dict(label=f"v{i}",sn=parents[i],tn=END.get(i,i),L=length,Rp=rp,Rd=rd,D=coefficient,
                 creep=a,M=count,external_pressure=csf*MM if i in BRAIN else 0.)
        if r:
            total = r*MM*1.e6
            radius = dict(proximal=rp,midpoint=.5*(rp+rd),distal=rd)[split]
            z = math.sqrt(RHO/D)/(math.pi*radius**2)
            # Preserve RT. Test both raw proximal and bounded alternatives.
            if split!="proximal":
                z = min(.4*total,max(.05*total,z))
            if not 0.<z<total:
                raise ValueError(f"non-passive outlet {i}")
            v["wk3"] = dict(Z=z,R=total-z,C=c*1.e-11/MM)
        if compression is not None and 96<=i<=99:
            eps, alpha, beta, follow = compression
            ratio = 1./6. if i==96 else 1.
            v["compression"] = dict(epsilon=ratio*eps, alpha=ratio*alpha if r else 0.,
                                    beta=ratio*beta if r else 0.,follow_Z=follow if r else False)
        vessels.append(v)
    degree = Counter(j for v in vessels for j in [v["sn"], v["tn"]])
    terminals = {v["tn"] for v in vessels if "wk3" in v}
    if len(degree)!=100 or len(terminals)!=47 or {k for k,x in degree.items() if x==1}!=terminals|{0}:
        raise ValueError("Reymond junction or terminal mismatch")
    if drive in ("bounds","figure4"):
        e = np.loadtxt(folder/"elastance.csv",delimiter=",",skiprows=1)
    else:
        column = {"axis": 1, "minus_pixel": 2, "plus_pixel": 3}[drive]
        e = np.loadtxt(folder/"axis.csv",delimiter=",",skiprows=1,usecols=(0,column))
    e[:, 0] /= PERIOD
    e[:, 1] *= MM*1.e6
    solver = dict(scheme="reymond",junction=junction,flow_history=history,Period=PERIOD,
                  steps_per_cycle=steps,max_cycles=cycles,
                  min_cycles=min(5,cycles),cycle_tolerance=tolerance,creep=physics[0]=="1",
                  shear="womersley" if physics[1]=="1" else "parabolic",
                  convection="womersley" if physics[2]=="1" else "parabolic",
                  observe=[f"v{i}" for i in sorted(MONITOR)])
    if friction_rule!="trapezoid":
        solver["friction_rule"]=friction_rule
    if field_tolerance:
        solver["field_tolerance"]=field_tolerance
    if spatial!="element":
        solver["spatial"]=spatial
    if parabolic_area!="reference":
        solver["parabolic_area"]=parabolic_area
    heart = dict(elastance=e.tolist(),dead_volume=15.e-6,initial_volume=190.e-6,
                 filling_pressure=14.*MM, filling_resistance=.003*MM*1.e6,
                 kappa=500., maximum_elastance=2.6*MM*1.e6)
    boundary = dict(inlet_node=0, initial_pressure=100.*MM, initial_flow=initial*1.e-6,
                    venous_pressure=0., heart=heart)
    if drive=="figure4":
        if compression is not None:
            raise ValueError("no coronaries distal to the Figure 4A probe")
        # Isolate wave transmission downstream of the assumed 4A site.
        # Never treat a prescribed trace as a validation observation.
        proximal = {1,96,97,98,99}
        vessels = [v for j,v in enumerate(vessels,1) if j not in proximal]
        solver["observe"] = [f"v{i}" for i in sorted(MONITOR-proximal)]
        root = next(v for v in vessels if v["label"]=="v95")
        root["L"] *= .5
        root["Rp"] = .5*(root["Rp"]+root["Rd"])
        root["M"] = resolution(root["L"])
        flow = np.loadtxt(folder/"panels.csv",delimiter=",",skiprows=1,usecols=1)*1.e-6
        boundary.pop("heart")
        boundary.update(inlet_node=1,
                        inflow=np.column_stack((np.arange(801)/800.,np.r_[flow,flow[0]])).tolist())
    return dict(project_name="Reymond2009",outputDir="results",solver=solver,
                blood=dict(rho=RHO,mu=.004),network=vessels,reymond=boundary)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source",type=Path)
    cli.add_argument("case",type=Path)
    cli.add_argument("--steps",type=int,default=800)
    cli.add_argument("--dx",type=float,default=.01)
    cli.add_argument("--cycles",type=int,default=40)
    cli.add_argument("--tolerance",type=float,default=.0005)
    cli.add_argument("--physics",default="111")
    cli.add_argument("--split",default="proximal")
    cli.add_argument("--drive", choices=["bounds","axis","minus_pixel","plus_pixel","figure4"], default="bounds")
    cli.add_argument("--junction",choices=["pressure","total_head"], default="pressure")
    cli.add_argument("--spatial",choices=["element","nodal"],default="element")
    cli.add_argument("--intervals",type=int)
    cli.add_argument("--field-tolerance",type=float,default=0.)
    cli.add_argument("--friction-rule",choices=["trapezoid","conical"],default="trapezoid")
    cli.add_argument("--parabolic-area",choices=["reference","instantaneous"],default="reference")
    args=cli.parse_args()
    case=network(args.source,args.dx,args.steps,args.cycles,args.tolerance,args.physics,args.split,
                 drive=args.drive,junction=args.junction,spatial=args.spatial,
                 intervals=args.intervals,parabolic_area=args.parabolic_area,field_tolerance=args.field_tolerance,
                 friction_rule=args.friction_rule)
    args.case.mkdir(parents=True)
    (args.case/"case.json").write_text(json.dumps(case,indent=2,allow_nan=False)+"\n")
