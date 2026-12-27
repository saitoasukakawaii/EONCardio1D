"""Audit the pinned Coupling 356f12c2 native fixture using its two exported beats.

Reconstruct the initial inventory, signed port budgets, pressure transfers,
chamber laws and channel tolerances without reading an upstream pass flag.
See tests/native_fixture.hpp and tests/test_native_periodic.cpp at the pinned
revision. Not a checker for arbitrary Cardio0D/1D configurations.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

PERIOD=.8
PHASES=40
STEP=PERIOD/PHASES
MM=133.322387415  # Pa per mmHg in this specific coupling adapter
HEART_RATE=75.
LOCATIONS=("aorta","distal_artery","proximal_vein","venous_return")
PORTS=("h_Ain","h_Vout","artery_in","artery_out","vein_in","vein_out","b_Aout","b_Vin")
DOMAINS=("heart_lung","artery","vein","distal_bed")
FILES=("periodic_previous.csv","periodic_next.csv","periodic_metadata.json")


def need(ok,message):
    if not ok:
        raise ValueError(message)


def expected_channels():
    tolerances={"p_"+name:1. for name in LOCATIONS}
    tolerances.update({"q_"+name:1.e-9 for name in PORTS})
    for domain,n in [(0,8),(2,4)]:
        for field,count,scale in [("p",n,.01),("v",n,.005),("q",n-1,.01)]:
            tolerances.update({f"d{domain}_{field}_{j}":scale for j in range(count)})
    for vessel in ("artery","vein"):
        for key in ("area","flow"):
            tolerances.update({f"v_{vessel}_{key}_{j}":1.e-9 for j in range(20)})
    return tolerances


def read(file):
    with file.open(newline="") as f:
        data=csv.DictReader(f)
        need(data.fieldnames==["phase_s",*expected_channels()],"missing or reordered channels")
        rows=[]
        for j,row in enumerate(data,1):
            need(None not in row and None not in row.values(),"truncated or extra fields")
            r={k:float(v) for k,v in row.items()}
            need(all(map(math.isfinite,r.values())),"nonfinite waveform")
            need(abs(r["phase_s"]-j*STEP)<1.e-14,"incorrect phase")
            rows.append(r)
    need(len(rows)==PHASES,"incomplete beat")
    return rows


def initial_volumes():
    # Independently invert the initial venous wall law by bisection.
    stiffness=70000.*(.0005/.005)**3/(12.*(1.-.5**2))
    lo,hi=1.,3.
    for _ in range(60):
        mid=.5*(lo+hi)
        if stiffness*(mid**10-mid**(-1.5))<1000.:
            lo=mid
        else:
            hi=mid
    # Storage nodes have V0=20 mL. Pressure reservoirs start at zero volume.
    return ((120.+8./.15+8./.12+5./.12+5./.1+10000./MM/.8+15./.2)*1.e-6,
            .1*math.pi*.003**2,.1*math.pi*.005**2*mid,
            (40.+10000./MM/.3+1000./MM/.1)*1.e-6)


def volumes(row):
    def storage(d,n):
        values=[row[f"d{d}_v_{j}"] for j in range(n)]
        need(min(values)>=0.,"negative 0D volume")
        return 1.e-6*math.fsum(values)
    def tube(name):
        cells=[row[f"v_{name}_area_{j}"] for j in range(20)]
        need(min(cells)>0.,"nonpositive 1D area")
        return (.1/20)*math.fsum(cells)
    return storage(0,8),tube("artery"),tube("vein"),storage(2,4)


def activation(t):
    # Liang et al. 2014, Eqs. 5,6,9,10. Use sin^2 in place of (1-cos)/2.
    tv=.714*(-.33*PERIOD**2+.69*PERIOD+.029)
    ta=.6*tv
    tau=.001*(30.2*math.exp(-HEART_RATE/81.2)+31.4)
    t%=PERIOD
    age=(t+ta+.05)%PERIOD
    atrial=math.sin(.5*math.pi*age/ta)**2 if age<2.*ta else 0.
    if t<=tv:
        angle=.5*math.pi*t/tv
        ventricular=math.sin(angle)**2+math.exp(-(PERIOD-tv)/tau)*math.cos(angle)
    else:
        ventricular=math.exp(-(t-tv)/tau)
    return atrial,ventricular

def constitutive(row):
    a,v=activation(row["phase_s"])
    laws={0:(.15+.1*a,.12+1.5*v,.12+.08*a,.10+.5*v,.8,.2,None,None),
          2:(None,.3,.1,None)}
    # Each tuple is (source, target, resistance, ideal forward valve).
    edges={0:((0,1,.03,True),(1,4,.03,True),(2,3,.03,True),(3,5,.03,True),
              (5,0,.15,False),(4,6,.1,False),(7,2,.1,False)),
           2:((0,1,.1,False),(1,2,1.,False),(2,3,.1,False))}
    p_error=q_error=0.
    for d,coefficients in laws.items():
        p=[row[f"d{d}_p_{i}"] for i in range(len(coefficients))]
        for i,e in enumerate(coefficients):
            volume=row[f"d{d}_v_{i}"]
            if e is None:
                need(volume==0.,"spurious reservoir storage")
            else:
                p_error=max(p_error,abs(p[i]-e*(volume-20.)))
        for i,(s,t,r,valve) in enumerate(edges[d]):
            expected=(p[s]-p[t])/r
            if valve:
                expected=max(0.,expected)
            q_error=max(q_error,abs(row[f"d{d}_q_{i}"]-expected))
    return p_error,q_error


def check_metadata(info):
    need(type(info["cycles"]) is int and 3<=info["cycles"]<=100,"cycle count")
    need(type(info["stable_cycles"]) is int and 2<=info["stable_cycles"]<info["cycles"],
         "convergence count")
    need(info["next_beat_exact_replay"] is True,"missing native restart check")
    need(0.<=info["reported_error"]<=1. and 0.<=info["inventory_drift_m3"]<1.e-9,
         "invalid solver report")
    need(info["pressure_abs_pa"]==1. and info["flow_abs_m3_s"]==1.e-9 and
         info["relative"]==.001 and
         info["state_tolerances"]==list(expected_channels().values())[12:],
         "changed fixture tolerances")


def analyze(previous,following,info):
    check_metadata(info)
    need(len(previous)==len(following)==PHASES,"missing waveform")
    initial=math.fsum(initial_volumes())
    last=None
    pressure=flow=interface=transfer=budget=deviation=0.
    period_volumes=[]
    for i,row in enumerate(previous+following):
        p,q=constitutive(row)
        pressure=max(pressure,p)
        flow=max(flow,q)
        for name,port in zip(LOCATIONS,("d0_p_6","d2_p_0","d2_p_3","d0_p_7"),strict=True):
            transfer=max(transfer,abs(row["p_"+name]-MM*row[port]))
        flux=[row["q_"+name] for name in PORTS]
        for a,b in ((0,2),(3,6),(7,4),(5,1)):
            interface=max(interface,abs(flux[a]+flux[b]))
        now=volumes(row)
        if last is not None:
            # q channels are average inward fluxes for the bin ending now.
            # The first bin of the replay starts at previous[-1].
            for j in range(len(DOMAINS)):
                budget=max(budget,abs((now[j]-last[j])-STEP*(flux[2*j]+flux[2*j+1])))
        drift=abs(math.fsum(now)-initial)
        deviation=max(deviation,drift)
        if (i+1)%PHASES==0:
            period_volumes.append(drift)
        last=now
    need(pressure<1.e-7 and flow<1.e-7,"0D constitutive residual")
    need(transfer<1.e-6,"port pressure mismatch")
    need(interface<1.e-10,"junction flux")
    need(budget<1.e-12,"phase volume budget")
    need(deviation<1.e-9,"reconstructed inventory drift")
    # Match the beat when drift was measured, before the extra replay.
    gap=abs(period_volumes[0]-info["inventory_drift_m3"])
    need(gap<1.e-17,"metadata inventory disagrees with reconstructed total")
    tolerances=expected_channels()
    worst=(0.,"",0.)
    for a,b in zip(previous,following,strict=True):
        need(a["phase_s"]==b["phase_s"],"misaligned samples")
        for col,scale in tolerances.items():
            error=abs(a[col]-b[col])/(scale+.001*max(abs(a[col]),abs(b[col])))
            if error>worst[0]:
                worst=(error,col,a["phase_s"])
    need(worst[0]<=1.,"nonperiodic fields")
    return dict(status="pass",scope="synthetic 356f12c2 native fixture",cycles=info["cycles"],
                samples_per_beat=PHASES,channels=len(tolerances),checked_intervals=2*PHASES-1,
                initial_m3=initial,drift_at_convergence_m3=period_volumes[0],
                drift_after_replay_m3=period_volumes[1],inventory_peak_error_m3=deviation,
                metadata_gap_m3=gap,max_domain_error_m3=budget,
                interface_m3_s=interface,pressure_transfer_Pa=transfer,pressure_law_mmHg=pressure,
                branch_law_mL_s=flow,max_scaled_change=worst[0],worst_channel=worst[1],
                worst_phase_s=worst[2])

def audit(directory):
    a,b,metadata=[directory/name for name in FILES]
    result=analyze(read(a),read(b),json.loads(metadata.read_text()))
    result["sha256"]={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (a,b,metadata)}
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    text=json.dumps(audit(args.directory),indent=2,allow_nan=False)+"\n"
    args.output.write_text(text)
    print(text,end="")
