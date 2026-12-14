#!/usr/bin/env python3
"""Build explicit synthetic multiscale extensions of pinned reduced 0D example.

Only cardiac parameters are literature-derived. The inserted geometries,
resistive connections, and redistributed loads are engineering test choices.
"""
import argparse
import copy
import hashlib
import json
import pathlib
import yaml

def generate(source,out):
    raw=source.read_bytes();base=yaml.safe_load(raw)
    out.mkdir(parents=True,exist_ok=False)
    for case in ("arterial-y","arterial-venous-y","systemic-pulmonary","high-resistance","stiff-artery"):
        c=copy.deepcopy(base);modules=c["modules"]
        c["title"]="Synthetic "+case+"; not Mynard 2015 whole-circulation reproduction"
        network=[];bindings=[]
        def module(**kwargs):modules.append(kwargs)
        def replace(name,**kwargs):
            matches=[m for m in modules if m["name"]==name]
            if len(matches)!=1:raise ValueError(f"unexpected upstream module: {name}")
            matches[0].update(kwargs)
        def remove(name):
            if sum(m["name"]==name for m in modules)!=1:raise ValueError(name)
            modules[:]=[m for m in modules if m["name"]!=name]
        def port(node,name,pressure,adjacent,resistance,inlet):
            module(type="Pressure",name=name,P=pressure)
            module(type="R",name="leg_"+name,**{"from":adjacent if inlet else name,
                   "to":name if inlet else adjacent,"R":resistance})
            bindings.append({"node1d":node,"node0d":name})
        def vessel(label,sn,tn,L,r,E,h,pressure,kind="artery",inlet=False,outlet=False):
            v={"label":label,"sn":sn,"tn":tn,"L":L,"M":20,"R0":r,"E":E,"h0":h,
               "Pd":pressure if kind=="artery" else 0,"Pinit":pressure,"vesselType":kind,
               "reconstruction":"mc","gamma_profile":2}
            if inlet:v["inlet"]="external"
            if outlet:v["outletType"]="external"
            network.append(v)
        # Two separate terminal beds preserve total nominal parallel conductance.
        remove("systemic")
        for suffix in ("left","right"):
            module(type="C",name="bed_"+suffix,C=1.,Vinit=80.)
            module(type="Bed",name="systemic_"+suffix,**{"from":"bed_"+suffix,"to":"SV",
                   "R0":1.78*(1.25 if case=="high-resistance" else 1.),"Ptm0":80,"Pzf":0})
        stiffness=1.25 if case=="stiff-artery" else 1.
        vessel("aorta",1,2,.2,.012,700000*stiffness,.0012,10665.7909932,inlet=True)
        vessel("artery_left",2,3,.15,.009,700000*stiffness,.0009,10665.7909932,outlet=True)
        vessel("artery_right",2,4,.18,.008,700000*stiffness,.0008,10665.7909932,outlet=True)
        port(1,"Ain",80,"SA",.05,True)
        port(3,"ALout",80,"bed_left",.1,False)
        port(4,"ARout",80,"bed_right",.1,False)
        if case!="arterial-y":
            remove("return")
            vessel("vena_cava",5,6,.2,.015,70000,.002,666.611937075,kind="vein",inlet=True,outlet=True)
            port(5,"Vin",5,"SV",.005,True);port(6,"Vout",5,"RA",.005,False)
        if case in ("systemic-pulmonary","high-resistance","stiff-artery"):
            module(type="C",name="lung_in",C=1.,Vinit=11.)
            replace("pulmonary",**{"from":"lung_in"})
            vessel("pulmonary_artery",7,8,.12,.012,250000,.0012,11*133.322387415,inlet=True,outlet=True)
            port(7,"PAin",11,"PA",.01,True);port(8,"PAout",11,"lung_in",.01,False)
            remove("pulmonary_return")
            vessel("pulmonary_vein",9,10,.1,.012,70000,.0018,10*133.322387415,kind="vein",inlet=True,outlet=True)
            port(9,"PVin",10,"PV",.005,True);port(10,"PVout",10,"LA",.005,False)
        one={"blood":{"rho":1060,"mu":.004,"sigma":.5},
             "solver":{"Period":60/base["hr"],"Ccfl":.5,"couplingConservativeJunctions":True},
             "network":network}
        dst=out/case;dst.mkdir()
        setup={"case_id":case,"scope":"synthetic numerical test, no clinical or publication reproduction claim",
               "zero_d":"zero-d.yaml","one_d":"one-d.yaml","bindings":bindings,
               "max_macro_dt_s":2e-4,"max_0d_dt_s":4e-5,"phases":40,"max_cycles":80}
        for filename,data in (("case.yaml",setup),("one-d.yaml",one),("zero-d.yaml",c)):
            (dst/filename).write_text(yaml.safe_dump(data,sort_keys=False),encoding="utf-8")
    (out/"source.json").write_text(json.dumps({"input":str(source),"sha256":hashlib.sha256(raw).hexdigest(),
      "scope":"reduced upstream 0D example and synthetic distributed replacements"},indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("upstream_example",type=pathlib.Path);p.add_argument("output",type=pathlib.Path)
    a=p.parse_args();generate(a.upstream_example,a.output)
