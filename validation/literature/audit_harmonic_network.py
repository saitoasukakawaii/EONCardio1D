#!/usr/bin/env python3
"""Independent continuum transfer-matrix reference for elastic 1D + RCR."""
import argparse
import hashlib
import json
import pathlib
import numpy as np

RHO,MU,BETA=1060.,.004,700000*.1/(1-.5**2)
C0=np.sqrt(BETA/(2*RHO))
P0,QAMP=10000.,1e-8
GEOM={"root":(.1,.003),"left":(.08,.0025),"right":(.12,.002)}
LOAD={"root":(2e8,1e9,1e-10),"left":(2e8,1e9,1e-10),"right":(3e8,1.4e9,1.2e-10)}

def matrix(name,f,length_fraction=1.):
    length,r=GEOM[name];area=np.pi*r*r;w=2*np.pi*f
    d=8*np.pi*MU/(RHO*area)
    a=RHO*(d+1j*w)/area
    b=1j*w*area/(RHO*C0**2)
    g=np.sqrt(a*b);x=g*length*length_fraction
    # [p,q] at upstream = exp([[0,a],[b,0]]*length) at downstream.
    return np.array([[np.cosh(x),a/g*np.sinh(x)],
                     [b/g*np.sinh(x),np.cosh(x)]])

def reference(kind,f):
    w=2*np.pi*f
    def load(v):
        rp,rd,c=LOAD[v];return rp+rd/(1+1j*w*rd*c)
    def entry(v,z):
        return matrix(v,f)@np.array([z,1.])
    names=["root"] if kind=="tube" else ["root","left","right"]
    z={v:load(v) for v in names if v!="root" or kind=="tube"}
    if kind=="y":
        adm=sum(entry(v,z[v])[1]/entry(v,z[v])[0] for v in ("left","right"))
        z["root"]=1/adm
    q_end=QAMP/entry("root",z["root"])[1]
    junction=z["root"]*q_end
    q={"root":q_end}
    if kind=="y":
        for v in ("left","right"):
            q[v]=junction/entry(v,z[v])[0]
    result={}
    for v in names:
        p,flow=matrix(v,f,.5)@np.array([z[v],1.])*q[v]
        result[v+"_p"]=p;result[v+"_q"]=flow
        if kind=="tube" or v!="root":
            _,rd,c=LOAD[v];node={"root":2,"left":3,"right":4}[v]
            result[f"pc_{node}"]=q[v]*rd/(1+1j*w*rd*c)
    return result

def audit(kind,f,path):
    data=np.genfromtxt(path,names=True,delimiter=",")
    if data.shape!=(384,) or not all(np.isfinite(data[k]).all() for k in data.dtype.names):
        raise ValueError("incomplete/nonfinite final three cycles")
    phase=np.tile(np.arange(1,129)/128,3)
    cycles=np.repeat([28,29,30],128)
    if not np.array_equal(data["cycle"],cycles) or not np.allclose(data["phase"],phase,rtol=0,atol=1e-13):
        raise ValueError("cycle/phase mismatch")
    if not np.allclose(data["t"],(cycles-1+phase)/f,atol=1e-12,rtol=0):
        raise ValueError("physical time mismatch")
    refs=reference(kind,f)
    names=["root"] if kind=="tube" else ["root","left","right"]
    initial=sum(np.pi*GEOM[k][1]**2*GEOM[k][0] for k in names)
    storage=np.zeros(len(data))
    for v in names:
        if kind=="y" and v=="root":continue
        node={"root":2,"left":3,"right":4}[v]
        storage+=LOAD[v][2]*(data[f"pc_{node}"]-P0)
    storage_error=float(np.max(np.abs(storage-data["storage_load"])))
    mass=float(np.max(np.abs(data["volume_1d"]+storage-initial-data["cumulative_in"]+data["cumulative_distal"])))
    metrics={}
    for ch,z in refs.items():
        y=data[ch]-(P0 if ch.endswith("_p") or ch.startswith("pc_") else 0.)
        signal=max(abs(z),1e-14 if ch.endswith("_q") else 1e-5)
        beats=y.reshape(3,128)
        observed=np.mean(2*beats[-1]*np.exp(-2j*np.pi*phase[-128:]))
        exact=np.real(z*np.exp(2j*np.pi*phase[-128:]))
        periodic=max(float(np.sqrt(np.mean((a-b)**2))/signal) for a,b in zip(beats[:-1],beats[1:]))
        metrics[ch]={"complex_error":float(abs(observed-z)/signal),
                     "waveform_rms":float(np.sqrt(np.mean((beats[-1]-exact)**2))/signal),
                     "phase_error_rad":float(np.angle(observed/z)),"periodic":periodic}
    worst=max(m["waveform_rms"] for m in metrics.values())
    ok=mass<1e-14 and storage_error<1e-17 and max(m["periodic"] for m in metrics.values())<.005
    return {"kind":kind,"frequency_hz":f,"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
            "mass_m3":mass,"storage_error_m3":storage_error,"worst_waveform_rms":worst,
            "checks":metrics,"ledger_periodic_pass":ok}

def main(root):
    results=[]
    for kind in ("tube","y"):
        for f in (2,5):
            group=[]
            for n in (20,40,80):
                x=audit(kind,f,root/f"{kind}-{f}-{n}.csv");x["cells_per_vessel"]=n;group.append(x)
            group[-1]["fine_pass"]=group[-1]["worst_waveform_rms"]<.05
            group[-1]["refinement_pass"]=group[-1]["worst_waveform_rms"]<=group[0]["worst_waveform_rms"]+.002
            results+=group
    report={"scope":"linear continuum reference versus nonlinear native RCR-loaded network",
            "cases":results,
            "pass":all(x["ledger_periodic_pass"] and x.get("fine_pass",True) and x.get("refinement_pass",True) for x in results)}
    (root/"harmonic-audit.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2,allow_nan=False))
    return 0 if report["pass"] else 1

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("directory",type=pathlib.Path)
    raise SystemExit(main(p.parse_args().directory))
