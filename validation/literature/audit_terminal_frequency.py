#!/usr/bin/env python3
"""Independent frequency-domain RCR audit; only standard library required."""
import cmath
import csv
import hashlib
import json
import math
import pathlib
import sys

RP,RD,C,P0=2e8,1.8e9,2e-10,10000.
FREQ=(.5,2.,10.)
GRIDS=(32,64,128)
AMP=1e-6

def audit(path):
    groups={}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            row={k:float(v) for k,v in row.items()}
            if not all(math.isfinite(v) for v in row.values()):
                raise ValueError("nonfinite terminal receipt")
            key=(row["frequency_hz"],row["steps_per_cycle"])
            groups.setdefault(key,[]).append(row)
    if set(groups)!={(f,n) for f in FREQ for n in GRIDS}:
        raise ValueError("incomplete frequency/resolution grid")
    results=[]
    for f in FREQ:
        errors=[]
        for n in GRIDS:
            rows=groups[f,n];h=1/(f*n);w=2*math.pi*f
            if len(rows)!=n:
                raise ValueError("incomplete cycle")
            z=RP+RD/(1+1j*w*RD*C)
            qhat=0j;phat=0j;mass=0.;continuity=0.;wave=0.
            for k,row in enumerate(rows):
                t=(k+.5)*h;q=AMP*math.cos(w*t)
                if abs(row["t_mid"]-t)>1e-12 or abs(row["dt"]-h)>1e-12 or abs(row["q"]-q)>1e-15:
                    raise ValueError("wrong time or forcing")
                a=row["pc_before"];b=row["pc_after"];p=row["p_mean"]
                # Rebuild storage and distal exchange from endpoints and mean pressure.
                storage=C*(b-a)
                distal=h*(p-RP*q-P0)/RD
                mass=max(mass,abs(storage+distal-h*q),abs(storage-row["storage_change"]),
                         abs(distal-row["distal_volume"]))
                continuity=max(continuity,abs(b-rows[(k+1)%n]["pc_before"]))
                e=cmath.exp(-1j*w*t)
                qhat+=q*e*2/n;phat+=(p-P0)*e*2/n
                # Held-flow exact state recurrence independent of the production formula.
                exact=P0+RD*q+(a-P0-RD*q)*math.exp(-h/(RD*C))
                wave=max(wave,abs(exact-b))
            observed=phat/qhat;err=abs(observed-z)/abs(z);errors.append(err)
            results.append({"frequency_hz":f,"steps":n,"observed_real":observed.real,
                            "observed_imag":observed.imag,"reference_real":z.real,"reference_imag":z.imag,
                            "relative_complex_error":err,"phase_error_rad":cmath.phase(observed/z),
                            "max_mass_m3":mass,"max_continuity_pa":continuity,"max_state_error_pa":wave,
                            "pass":mass<1e-18 and continuity<1e-8 and wave<1e-8 and err<.01})
        order=math.log(errors[0]/errors[-1],2)/2
        results[-1]["observed_order"]=order
        results[-1]["pass"] &= errors[-1]<.001 and order>1.8
    return {"scope":"isolated native RCR vs continuous harmonic impedance; not a paper waveform",
            "raw_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"cases":results,
            "pass":all(x["pass"] for x in results)}

if __name__=="__main__":
    report=audit(pathlib.Path(sys.argv[1]))
    output=json.dumps(report,indent=2,allow_nan=False)+"\n"
    pathlib.Path(sys.argv[2]).write_text(output,encoding="utf-8")
    print(output)
    raise SystemExit(0 if report["pass"] else 1)
