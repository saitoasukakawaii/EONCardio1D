"""Independent numerical checks of the native Reymond CSVs (all SI)."""

from dataclasses import dataclass
from pathlib import Path
import csv
import math
import numpy as np

from reymond_network import MM
from reymond_sources import SITES


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def need(ok, message):
    if not ok:
        raise ValueError(message)


def finite(a, name):
    a=np.asarray(a,dtype=float)
    need(np.isfinite(a).all(),name+" nonfinite")
    return a


def peak(a):
    return float(np.max(np.abs(a)))


def check_series(out, case):
    cycles = rows(out/"cycles.csv")
    cfg = case["solver"]
    n = len(cycles)
    field_tol=cfg.get("field_tolerance",0.)
    fields=("area_peak_change","stress_peak_change","flux_peak_change")
    if field_tol:
        need(all(k in cycles[0] for k in fields) if cycles else False,"missing field diagnostics")
    need(3<=n<=cfg["max_cycles"] and n>=cfg["min_cycles"],"cycle count")
    for i,r in enumerate(cycles):
        need(int(r["cycle"])==i+1 and None not in r,"cycle order")
        for key,value in r.items():
            if key in ("p_rel_l2","q_rel_l2","p_peak_change","q_peak_change",
                       "p_station","q_station","p_point_change","q_point_change",*fields):
                if i==0:
                    need(value=="","undefined first cycle change")
                    continue
                need(float(value)>=0.,"negative cycle change")
                # Zero at an ideal closed valve can have nonzero roundoff
                # on the next beat. Pointwise relative error then diverges.
                if key=="q_point_change":
                    continue
            need(math.isfinite(float(value)),"nonfinite "+key)
        need(0.<float(r["min_area_ratio"])<=1.,"area range")
        need(0.<=float(r["mean_iterations"])<=int(r["max_iterations"])<=16,"Newton range")
    good = [max(float(r[k]) for k in ("p_peak_change","q_peak_change"))<cfg["cycle_tolerance"]
            for r in cycles[1:]]
    if field_tol:
        good=[ok and max(float(r[k]) for k in fields)<field_tol
              for ok,r in zip(good,cycles[1:],strict=True)]
    stop = next((j for j in range(max(3,cfg["min_cycles"]),n+1) if good[j-3] and good[j-2]),None)
    need(stop==n if cfg["cycle_tolerance"]>0. else n==cfg["max_cycles"],"cycle stopping rule")
    limits=dict(junction_m3_s=2.e-16,mass_m3_s=2.e-16,wk3_m3_s=2.e-16,heart_m3_s=2.e-16,
                momentum_Pa=2.e-8,head_Pa=2.e-8,inventory_m3_s=5.e-15)
    for name,limit in limits.items():
        need(all(0.<=float(r[name])<=limit for r in cycles),"residual "+name)
    return cycles


def budget(out,case,cycles):
    n=case["solver"]["steps_per_cycle"]
    dt=case["solver"]["Period"]/n
    ledger=rows(out/"ledger.csv")
    need(len(ledger)==n+1,"ledger count")
    cols={}
    for k in ledger[0]:
        start=1 if k in ("inlet_m3_s","distal_m3_s","error_m3_s") else 0
        if start:
            need(ledger[0][k]=="","unexpected flux at initial instant")
        cols[k]=finite([r[k] for r in ledger[start:]],k)
    need(np.array_equal(cols["step"],np.arange(n+1)) and
         peak(cols["t_s"]-dt*np.arange(n+1))<1.e-14,"ledger clock")
    v=cols["volume_m3"]
    old=cols["previous_m3"]
    need(np.array_equal(old[1:],v[:-1]),"ledger history")
    inflow=cols["inlet_m3_s"]
    distal=cols["distal_m3_s"]
    command=case["reymond"]
    a=np.zeros(n+1)
    edv=esv=0.
    if "heart" in command:
        h=command["heart"]
        e=cols["E_star_Pa_m3"]
        lv=cols["lv_m3"]
        ps=cols["p_star_Pa"]
        qi=cols["mitral_m3_s"]
        qo=cols["aortic_m3_s"]
        a=e*(1.-h["kappa"]*qo)/h["maximum_elastance"]
        need(peak(e-np.interp(np.arange(n+1)/n,*np.array(h["elastance"]).T))<1.e-5,"heart drive")
        need(min(qi)>=0 and min(qo)>=0 and min(a)>=0. and max(a)<=1. and
             np.array_equal(qo[1:],inflow),"valve sign or flow")
        need(min(lv)>h["dead_volume"] and peak(e*(lv-h["dead_volume"])-ps)<1.e-7,"Eq. 17")
        need(peak(qi-np.maximum(h["filling_pressure"]-ps,0.)/h["filling_resistance"])<1.e-15,
             "filling law")
        need(peak((1.5*np.diff(lv)[1:]-.5*np.diff(lv)[:-1])/dt+qo[2:]-qi[2:])<1.e-15,
             "ventricular ledger")
        external=qi[1:]
        edv,esv=1.e6*max(lv),1.e6*min(lv)
    else:
        external=np.interp(np.arange(1,n+1)/n,*np.array(command["inflow"]).T)
        need(peak(inflow-external)<1.e-16,"prescribed input")
    discrepancy=(1.5*np.diff(v)-.5*np.diff(old))/dt+distal-external
    need(peak(discrepancy)<5.e-14 and peak(discrepancy-cols["error_m3_s"])<5.e-14,
         "volume time ledger")
    for name,y in [("inlet_m3",inflow),("distal_m3",distal),("inventory_integral_m3",cols["error_m3_s"])]:
        need(abs(y.sum()*dt-float(cycles[-1][name]))<1.e-16,"cycle integral "+name)
    return cols,a,dict(lv_max_ml=edv,lv_min_ml=esv,rate_m3_s=peak(discrepancy),
                       inlet_ml=1.e6*dt*inflow.sum(),distal_ml=1.e6*dt*distal.sum(),
                       inventory_ml=1.e6*v[-1])


def capacitors(out,case,ledger,activation):
    n=case["solver"]["steps_per_cycle"]
    loads=[v for v in case["network"] if "wk3" in v]
    count=len(loads)
    z=np.loadtxt(out/"capacitors.csv",skiprows=1,delimiter=",",converters={1:lambda x: int(x[1:])})
    z=finite(z,"capacitors").reshape(n+1,count,5)
    need(np.all(z[:,:,0]==np.arange(n+1)[:,None]) and
         np.all(z[:,:,1]==[int(v["label"][1:]) for v in loads]),"capacitor order")
    need(peak(z[1:,:,4].sum(axis=1)-ledger["distal_m3_s"])<1.e-16,"distal flow sum")
    p0=case["reymond"]["venous_pressure"]
    result={}
    for v,data in zip(loads,z.transpose(1,0,2),strict=True):
        w=v["wk3"]
        m=v.get("compression",{})
        c=w["C"]*(1.-m.get("alpha",0.)*activation)
        ratio=1.+m.get("beta",0.)*activation
        r=w["R"]*(ratio if m.get("follow_Z",False) else 1.)
        pc,stored,q=data[:,2:].T
        need(peak((pc-p0)*c-stored)<1.e-17 and peak((pc-p0)/r-q)<1.e-17,"terminal load")
        result[v["label"]]=(pc,stored,q,w["Z"]*ratio)
    return result


def balances(out,case,ledger,caps):
    table=rows(out/"segments.csv")
    network=case["network"]
    flux={}
    rates=[]
    dt=case["solver"]["Period"]/case["solver"]["steps_per_cycle"]
    for row,v in zip(table,network,strict=True):
        need(row["label"]==v["label"],"segment identifier")
        qi,qo,start,end,last=finite([row[k] for k in
            ("inlet_m3","outlet_m3","initial_bdf_m3","final_bdf_m3","final_volume_m3")],"volume")
        need(last>0.,"segment volume")
        rates.append(qi-qo-end+start)
        for key,q in [(v["sn"],qi),(v["tn"],-qo)]:
            flux[key]=flux.get(key,0.)+q
    flux[case["reymond"]["inlet_node"]]-=dt*ledger["inlet_m3_s"].sum()
    for v in network:
        if "wk3" in v:
            flux.pop(v["tn"])
    imbalance=peak(list(flux.values()))
    need(peak(rates)<2.e-15 and imbalance<2.e-15,"segment or junction volume")
    expected=sum(float(r["final_volume_m3"]) for r in table)+sum(z[1][-1] for z in caps.values())
    if "lv_m3" in ledger:
        expected+=ledger["lv_m3"][-1]
    need(abs(expected-ledger["volume_m3"][-1])<1.e-16,"final volume composition")
    return dict(segment_m3=peak(rates),junction_m3=imbalance)


@dataclass
class Run:
    metrics: dict
    signals: dict
    extras: dict


def waves(out,case,ledger,activation,caps):
    cfg=case["solver"]
    n=cfg["steps_per_cycle"]
    dt=cfg["Period"]/n
    layout=rows(out/"stations.csv")
    select=[]
    start=0
    for v in case["network"]:
        j=v["M"]
        group=layout[start:start+j+1]
        need(len(group)==j+1 and all(r["label"]==v["label"] and int(r["station"])==start+k
                                    and abs(float(r["x_m"])-v["L"]*k/j)<1.e-13
                                    for k,r in enumerate(group)),"station layout")
        if v["label"] in cfg["observe"]:
            need(j%2==0,"not a true midpoint")
            select.extend([start,start+j//2,start+j])
        start+=j+1
    need(len(layout)==start,"station count")
    z=finite(np.loadtxt(out/"waveforms.csv",delimiter=",",skiprows=1),"waves")
    z=z.reshape(n+1,len(select),8)
    need(np.all(z[:,:,0]==np.arange(n+1)[:,None]) and np.all(z[:,:,1]==select),"waveform order")
    need(z[:,:,4:6].min()>0.,"area bounds")
    mu=case["blood"]["mu"]
    rho=case["blood"]["rho"]
    u=np.zeros(n+1)
    stations={}
    junctions={}
    head=cfg["junction"]=="total_head"
    i=0
    for v in case["network"]:
        label=v["label"]
        if label not in cfg["observe"]:
            continue
        w=z[:,i:i+3,2:]
        i+=3
        p,q,area,elastic,tau,flux=w.transpose(2,0,1)
        stations[int(label[1:])]=(p/MM,q*1.e6)
        r=np.linspace(v["Rp"],v["Rd"],3)
        a0=math.pi*r*r
        u=np.maximum(u,np.max(np.abs(q/area),axis=1))
        for k,side in [(0,"sn"),(2,"tn")]:
            value=p[:,k]+(.5*rho*(q[:,k]/area[:,k])**2 if head else 0.)
            junctions.setdefault(v[side],[]).append(value)
        m=v.get("compression",{})
        d=v["D"]*(1.-m.get("epsilon",0.)*activation[:,None])
        pt=p-v["external_pressure"]
        exact=a0*(1.+d*(.4*(pt-100.*MM)+150.*MM*(
            np.arctan((pt-20.*MM)/(30.*MM))-math.atan(80./30.))))
        need(peak(elastic/exact-1.)<1.e-11,"elastic area law")
        if not cfg["creep"]:
            need(peak(area/elastic-1.)<1.e-12,"unexpected creep")
        ap=area if cfg.get("parabolic_area")=="instantaneous" else a0
        if cfg["shear"]=="parabolic":
            need(peak(tau+4.*mu*q/(np.sqrt(ap/math.pi)*ap))<1.e-10,"steady wall shear")
        if cfg["convection"]=="parabolic":
            need(peak(flux-4.*q*q/(3.*ap))<1.e-16,"parabolic momentum")
        else:
            need((flux-q*q/a0).min()>-1.e-16,"negative velocity variance")
        if label in caps:
            pc,volume,distal,resistance=caps[label]
            need(peak(p[:,-1]-pc-resistance*q[:,-1])<1.e-5,"proximal load")
            dv=(1.5*np.diff(volume)[1:]-.5*np.diff(volume)[:-1])/dt
            need(peak(q[2:,-1]-dv-distal[2:])<1.e-15,"WK3 balance")
    for ports in junctions.values():
        if len(ports)>1:
            need(peak(np.ptp(ports,axis=0))<1.e-7,"static or total pressure at junction")
    source=case["reymond"]
    p,q=stations[1 if "heart" in source else 95]
    need(peak(q[1:,0]*1.e-6-ledger["inlet_m3_s"])<1.e-15,"inlet transfer")
    if "heart" in source:
        qo,ps=ledger["aortic_m3_s"],ledger["p_star_Pa"]
        error=p[:,0]*MM-ps*(1.-source["heart"]["kappa"]*qo)
        need(peak(np.where(qo>0.,error,np.minimum(error,0.)))<1.e-6,"aortic valve condition")
    signals={k:stations[j][0 if key=="P" else 1][:-1,1].copy()
             for k,(key,j,_) in SITES.items() if k!="4A" or "heart" in source}
    # Keep source-side readings and alternate sites separate from scores.
    extra={"inlet_q":q[:-1,0].copy(),"inlet_p":p[:-1,0].copy()}
    for j,(p,q) in stations.items():
        extra[f"v{j}_q"]=q[:-1,1].copy()
        extra[f"v{j}_p"]=p[:-1,1].copy()
    return signals,extra,peak(u)


def audit(out: Path, case):
    cycles=check_series(out,case)
    ledger,activation,metric=budget(out,case,cycles)
    caps=capacitors(out,case,ledger,activation)
    metric.update(balances(out,case,ledger,caps))
    signals,extra,speed=waves(out,case,ledger,activation,caps)
    cfg=case["solver"]
    final=cycles[-1]
    metric.update(vessels=len(case["network"]),loads=len(caps),cells=sum(v["M"] for v in case["network"]),
                  cycles=len(cycles),steps=cfg["steps_per_cycle"],peak_speed_m_s=speed,
                  p_change=float(final["p_peak_change"]),q_change=float(final["q_peak_change"]),
                  q_pointwise=final["q_point_change"],p_pointwise=float(final["p_point_change"]),
                  min_area_ratio=min(float(r["min_area_ratio"]) for r in cycles),
                  max_iterations=max(int(r["max_iterations"]) for r in cycles))
    for col in ["junction_m3_s","mass_m3_s","wk3_m3_s","heart_m3_s","momentum_Pa","head_Pa",
                "inventory_m3_s"]:
        metric[col]=max(float(r[col]) for r in cycles)
    return Run(metric,signals,extra)
