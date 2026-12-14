#!/usr/bin/env python3
"""Compare declared author waveform(s) with native output, without fitted shifts.

The source is an exact archive member listed in the publisher receipt.
Explicit mapping is required: no guessing column identities, units or locations.
A successful waveform comparison alone does not authenticate input equivalence.
"""
import argparse
import hashlib
import io
import json
import pathlib
import zipfile
import numpy as np

UNITS={"pressure":{"Pa":1.,"kPa":1e3,"mmHg":133.322387415},
       "flow":{"m3/s":1.,"mL/s":1e-6,"L/min":1e-3/60},
       "area":{"m2":1.,"cm2":1e-4,"mm2":1e-6}}
TIME={"s":1.,"ms":1e-3}
def sha(data):return hashlib.sha256(data).hexdigest()
def checked(path,digest):
    data=path.read_bytes()
    if sha(data)!=digest:raise ValueError("SHA-256 mismatch: "+str(path))
    return data

def author_bytes(root,receipt,spec):
    matches=[v for v in receipt["files"] if v["name"]==spec["archive"]]
    if len(matches)!=1:raise ValueError("unidentified publisher archive")
    entry=matches[0];archive=checked(root/entry["name"],entry["sha256"])
    if spec.get("member"):
        matches=[m for m in entry["members"] if m["name"]==spec["member"]]
        if len(matches)!=1:raise ValueError("unidentified or ambiguous member")
        with zipfile.ZipFile(io.BytesIO(archive)) as z:
            data=z.read(spec["member"])
    else:data=archive
    if sha(data)!=spec["sha256"]:raise ValueError("author trace digest mismatch")
    return data

def table(data,spec):
    # Explicitly supported numeric text/CSV or MATLAB array, not inferred format.
    if spec["format"]=="text":
        delim=spec.get("delimiter")
        matrix=np.loadtxt(io.BytesIO(data),delimiter=delim,skiprows=int(spec.get("skip_rows",0)),ndmin=2)
    elif spec["format"]=="mat":
        from scipy.io import loadmat
        matrix=np.asarray(loadmat(io.BytesIO(data))[spec["variable"]])
        if spec.get("transpose",False):matrix=matrix.T
    else:raise ValueError("unsupported explicit data format")
    if matrix.ndim!=2 or len(matrix)<2 or not np.isrealobj(matrix) or not np.isfinite(matrix).all():
        raise ValueError("invalid numeric matrix")
    return matrix

def channel(mat,spec,kind):
    sign=spec.get("sign",1)
    if sign not in (-1,1) or kind!="flow" and sign!=1:raise ValueError("invalid orientation")
    ti,vi=spec["time_column"],spec["value_column"]
    if type(ti)!=int or type(vi)!=int or min(ti,vi)<0:raise ValueError("columns must be nonnegative integer indices")
    t=mat[:,ti]*TIME[spec["time_unit"]]-float(spec["phase_origin_s"])
    y=mat[:,vi]*UNITS[kind][spec["unit"]]*sign
    if np.any(np.diff(t)<=0) or not np.isfinite(t).all() or not np.isfinite(y).all():
        raise ValueError("non-increasing or nonfinite time")
    return t,y

def compare(a,b,period):
    t1,y1=a;t2,y2=b
    if not np.isfinite(period) or period<=0:raise ValueError("invalid period")
    if min(t1[0],t2[0])>0 or max(t1[0],t2[0])>0 or min(t1[-1],t2[-1])<period:
        raise ValueError("full cycle coverage required; no extrapolation")
    t=np.unique(np.r_[0.,period,t1[(t1>0)&(t1<period)],t2[(t2>0)&(t2<period)]])
    ref=np.interp(t,t1,y1);sim=np.interp(t,t2,y2);e=sim-ref;dt=np.diff(t)
    l2=lambda x:float(np.sum(dt*(x[:-1]**2+x[:-1]*x[1:]+x[1:]**2)/3))
    integral=lambda x:float(np.sum(dt*(x[:-1]+x[1:])/2))
    rms=np.sqrt(l2(e)/period);span=np.ptp(ref);norm=l2(ref)
    return {"rmse_si":float(rms),"relative_l2":float(np.sqrt(l2(e)/norm)) if norm>0 else None,
            "nrmse_pulse":float(rms/span) if span>0 else None,"max_error_si":float(np.max(np.abs(e))),
            "bias_si":integral(e)/period,"net_integral_error_si":integral(e),
            "peak_phase_error_s":float((t[np.argmax(sim)]-t[np.argmax(ref)]+period/2)%period-period/2)}

def run(manifest):
    s=json.loads(manifest.read_text());root=manifest.parent
    if s["schema"]!=1 or not s.get("case_id") or not s.get("paper_doi"):
        raise ValueError("missing case identity")
    archive_root=(root/s["archive_directory"]).resolve()
    receipt=json.loads(checked(archive_root/"receipt.json",s["receipt_sha256"]))
    if receipt.get("article")!=1586944 or receipt.get("version")!=1:
        raise ValueError("wrong author dataset")
    # A mapping carries the input/equations audit explicitly. It must be
    # reviewed by a human or independent reviewer before publication closure.
    if not s.get("input_equivalence_note") or not s.get("input_receipts"):
        raise ValueError("missing input-equivalence evidence")
    for item in s["input_receipts"]:checked(root/item["file"],item["sha256"])
    if not s.get("channels"):raise ValueError("empty channel list")
    result={}
    for ch in s["channels"]:
        name=ch["name"];kind=ch["kind"];site=ch["site"]
        if name in result or not site.get("vessel") or not np.isfinite(site["location_m"]):
            raise ValueError("duplicate or unidentified observation")
        a,b=ch["reference"],ch["simulation"]
        # No automatic pressure offsets or phase optimization.
        author=table(author_bytes(archive_root,receipt,a),a)
        sim=table(checked(root/b["file"],b["sha256"]),b)
        metrics=compare(channel(author,a,kind),channel(sim,b,kind),float(s["period_s"]))
        limits=ch["limits"]
        if not limits:raise ValueError("missing predeclared limits")
        checks={}
        for k,v in limits.items():
            if k not in metrics or not np.isfinite(v) or v<=0:raise ValueError("invalid acceptance limit")
            checks[k]=metrics[k] is not None and abs(metrics[k])<=v
        result[name]={"site":site,"kind":kind,"metrics":metrics,"checks":checks,"pass":all(checks.values())}
    return {"case":s["case_id"],"paper_doi":s["paper_doi"],"manifest_sha256":sha(manifest.read_bytes()),
            "receipt_sha256":s["receipt_sha256"],"scope":"waveform comparison; input-equivalence review remains separate",
            "channels":result,"pass":all(v["pass"] for v in result.values())}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("manifest",type=pathlib.Path);p.add_argument("output",type=pathlib.Path)
    a=p.parse_args();report=run(a.manifest);s=json.dumps(report,indent=2,allow_nan=False)+"\n"
    a.output.write_text(s,encoding="utf-8");print(s);raise SystemExit(0 if report["pass"] else 1)
