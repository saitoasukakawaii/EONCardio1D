#!/usr/bin/env python3
"""Fail-closed release checklist for LITVAL-01..16.

Reviewer receipts must be produced from actual runs and input-equivalence
review, not synthesized from the qualification matrix. SHA binding protects
against accidental reuse of stale files, not forged reviewer decisions.
"""
import argparse
import hashlib
import json
import pathlib
import re

MATRIX=pathlib.Path(__file__).with_name("qualification-matrix.json")
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def run(bundle,expected):
    req=json.loads(MATRIX.read_text())["stages"]
    if [s["id"] for s in req]!=[f"LITVAL-{i:02d}" for i in range(1,17)]:
        raise ValueError("invalid qualification matrix")
    if set(expected)!={"cardio0d","cardio1d","coupling"} or any(not re.fullmatch("[0-9a-f]{40}",x) for x in expected.values()):
        raise ValueError("three exact repository SHAs required")
    result=[]
    for stage in req:
        ident=stage["id"]
        missing=[];failed=[];accepted=[]
        for gate in stage["required"]:
            if gate=="all_01_15_pass":
                if not all(s["pass"] for s in result):failed.append(gate)
                else:accepted.append(gate)
                continue
            path=bundle/ident/(gate+".json")
            if not path.is_file():missing.append(gate);continue
            r=json.loads(path.read_text())
            if (r.get("stage")!=ident or r.get("gate")!=gate or
                r.get("commits")!=expected or r.get("status")!="pass" or
                not r.get("reviewer") or not r.get("review_note") or not r.get("artifacts")):
                failed.append(gate);continue
            valid=True
            for item in r["artifacts"]:
                p=(path.parent/item["path"]).resolve()
                if not p.is_relative_to(bundle.resolve()) or not p.is_file() or digest(p)!=item["sha256"]:
                    valid=False;break
            (accepted if valid else failed).append(gate)
        result.append({"stage":ident,"missing":missing,"failed":failed,"accepted":accepted,
                       "pass":not missing and not failed})
    return {"commits":expected,"matrix_sha256":digest(MATRIX),"stages":result,
            "pass":all(s["pass"] for s in result)}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("bundle",type=pathlib.Path)
    p.add_argument("--cardio0d",required=True);p.add_argument("--cardio1d",required=True);p.add_argument("--coupling",required=True)
    p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args()
    report=run(a.bundle,{"cardio0d":a.cardio0d,"cardio1d":a.cardio1d,"coupling":a.coupling})
    s=json.dumps(report,indent=2)+"\n";a.out.write_text(s,encoding="utf-8");print(s)
    raise SystemExit(0 if report["pass"] else 1)
