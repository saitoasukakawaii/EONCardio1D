"""Reference solution, step ledgers and failure paths for solver.scheme=reymond.

Only the Python standard library is needed. The harmonic target uses Bessel
and logarithmic transfer functions, independent of both time-domain memories.
"""
import cmath
import copy
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

MM = 133.322368
P0 = 100.*MM
PERIOD = .5
FLOW = 2.e-9


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def model(n, m):
    q = [[i/n, FLOW*math.cos(2.*math.pi*i/n)] for i in range(n)]
    q.append([1., FLOW])
    return dict(
        project_name="Reymond-harmonics", outputDir="raw",
        blood=dict(rho=1050., mu=.004),
        solver=dict(scheme="reymond", Period=PERIOD, steps_per_cycle=n, max_cycles=24),
        reymond=dict(inlet_node=0, initial_pressure=P0, venous_pressure=P0, inflow=q),
        network=[dict(label="v", sn=0, tn=1, L=.35, Rp=.004, Rd=.004, M=m,
                      D=.003/MM, creep=.10, wk3=dict(Z=6.e7, R=2.e8, C=6.e-10))])


def exact(case):
    tube = case["network"][0]
    rho, mu = case["blood"]["rho"], case["blood"]["mu"]
    s = complex(0., 2.*math.pi/PERIOD)
    r = tube["Rp"]
    a = math.pi*r*r
    x = s*rho*r*r/mu
    g = 0j
    for k in range(160, 2, -1):
        g = x/(2.*k+g)
    g = 4.+g
    if case["solver"].get("shear")=="parabolic":
        g = 4.
    memory = cmath.log((s+1./.00081)/(s+1./.41))
    if not case["solver"].get("creep", True):
        memory = 0.
    ca = a*tube["D"]*(.4+5./(1.+(80./30.)**2))
    z = (rho*s + 2.*mu*g/(r*r))/a
    y = s*ca*(1.+tube["creep"]*memory)
    term = tube["wk3"]
    load = term["Z"] + 1./(1./term["R"] + s*term["C"])
    k = cmath.sqrt(z*y)
    def pair(distance):
        c = cmath.cosh(k*distance)
        d = cmath.sinh(k*distance)/k
        return load*c + z*d, c + load*y*d
    incoming = pair(tube["L"])[1]
    expected = []
    for distance in (tube["L"], .5*tube["L"], 0.):
        p, q = pair(distance)
        expected.extend(FLOW*v/incoming for v in
                        (p, q, p*y/s, p*ca, -mu*g*q/(r*a)))
    return expected


def harmonic(out, case):
    n = case["solver"]["steps_per_cycle"]
    waves = rows(out/"waveforms.csv")
    check(len(waves)==3*(n+1), "endpoint and midpoint sampling")
    values = []
    for i in range(3):
        line = waves[i+3::3]
        for key in ("p_Pa","q_m3_s","area_m2","elastic_m2","tau_Pa"):
            # Subtract a constant before the DFT, especially for absolute pressure.
            shift = float(line[0][key])
            values.append(2.*sum((float(row[key])-shift)*cmath.exp(-2j*math.pi*(j+1)/n)
                                 for j,row in enumerate(line))/n)
    expected = exact(case)
    return max(abs(a/b-1.) for a,b in zip(values, expected, strict=True))


def balance(out, case):
    dt = case["solver"]["Period"]/case["solver"]["steps_per_cycle"]
    ledger = rows(out/"ledger.csv")
    caps = rows(out/"capacitors.csv")
    check(len(ledger)==case["solver"]["steps_per_cycle"]+1 and len(caps)==len(ledger),
          "cycle clock")
    peak = 0.
    for j,r in enumerate(ledger[1:], 1):
        check(int(r["step"])==j and abs(float(r["t_s"])-j*dt)<2.e-15,"sample index")
        v = float(r["volume_m3"])
        prev = float(ledger[j-1]["volume_m3"])
        check(float(r["previous_m3"])==prev,"volume history")
        old = float(ledger[j-1]["previous_m3"])
        q = float(r.get("mitral_m3_s", r["inlet_m3_s"]))
        distal = float(caps[j]["distal_m3_s"])
        check(distal==float(r["distal_m3_s"]),"distal discharge")
        error = (1.5*(v-prev)-.5*(prev-old))/dt + distal-q
        peak = max(peak, abs(error),abs(float(r["error_m3_s"])))
    check(peak<7.e-15,"inventory rate")
    for v in rows(out/"segments.csv"):
        residual = (float(v["inlet_m3"])-float(v["outlet_m3"])
                    -float(v["final_bdf_m3"])+float(v["initial_bdf_m3"]))
        check(abs(residual)<1.e-15,"segment volume")
    if not case["solver"].get("cycle_tolerance",0.):
        check(len(rows(out/"cycles.csv"))==case["solver"]["max_cycles"],"fixed cycles")


def nodal_residual(out,case):
    tube=case["network"][0]
    m=tube["M"]
    dt=case["solver"]["Period"]/case["solver"]["steps_per_cycle"]
    dx=tube["L"]/m
    rho=case["blood"]["rho"]
    waves=rows(out/"waveforms.csv")
    def vector(j,key):
        return [float(x[key]) for x in waves[j*(m+1):(j+1)*(m+1)]]
    def bdf(j,key):
        return [(1.5*x-2.*y+.5*z)/dt for x,y,z in
                zip(vector(j,key),vector(j-1,key),vector(j-2,key),strict=True)]
    worst_c=worst_m=0.
    for j in range(2,len(waves)//(m+1)):
        p,q,a,tau,f=[vector(j,key) for key in
                     ("p_Pa","q_m3_s","area_m2","tau_Pa","momentum_m4_s2")]
        da,dq=bdf(j,"area_m2"),bdf(j,"q_m3_s")
        d=[.5*(-3.*q[0]+4.*q[1]-q[2])]
        d.extend(.5*(q[i+1]-q[i-1]) for i in range(1,m))
        d.append(.5*(3.*q[-1]-4.*q[-2]+q[-3]))
        worst_c=max(worst_c,max(abs(dx*z+t) for z,t in zip(da,d,strict=True)))
        for i in range(1,m):
            radius=tube["Rp"]+(tube["Rd"]-tube["Rp"])*i/m
            if case["solver"].get("parabolic_area")=="instantaneous":
                if case["solver"]["shear"]=="parabolic":
                    radius=math.sqrt(a[i]/math.pi)
                    check(abs(tau[i]+4.*case["blood"]["mu"]*q[i]/(a[i]*radius))<1.e-12,
                          "instantaneous shear")
                if case["solver"]["convection"]=="parabolic":
                    check(abs(f[i]-4.*q[i]**2/(3.*a[i]))<1.e-18,"instantaneous flux")
            terms=dx*dq[i]+.5*(f[i+1]-f[i-1])-dx*2.*math.pi*radius*tau[i]/rho
            worst_m=max(worst_m,abs(.5*(p[i+1]-p[i-1])+rho*terms/a[i]))
    check(worst_c<3.e-16 and worst_m<3.e-8,"nodal BDF or space derivative")
    final=vector(len(waves)//(m+1)-1,"area_m2")
    exact=dx*(.25*(final[0]+final[-1])+1.25*(final[1]+final[-2])+sum(final[2:-2]))
    check(abs(exact-float(rows(out/"segments.csv")[0]["final_volume_m3"]))<1.e-17,"nodal mass rule")


def main(exe):
    with TemporaryDirectory() as tmp:
        base = Path(tmp)
        out = base/"raw"

        def run(case, reject=None):
            (base/"input.json").write_text(json.dumps(case))
            result = subprocess.run([exe, "-i", "input.json"], cwd=base, capture_output=True,
                                    text=True, timeout=45)
            log = result.stdout+result.stderr
            if reject:
                check(result.returncode!=0 and reject in log, f"expected {reject} in {log}")
                check(saved=={p.name: p.read_bytes() for p in out.glob("*.csv")},"overwritten result")
                check(not list(out.glob(".artery-run-*")),"staging leak")
            else:
                check(result.returncode==0, log)
                balance(out,case)

        # Near-rigid frustum. For constant Q the integral of dF/A is also
        # exact with the endpoint mean of 1/A. Test both flow directions.
        for m in [1,2,8]:
            for sign in [1.,-1.]:
                test=model(128,m)
                q=sign*1.2e-6
                rl,rr,length=.002,.001,.15
                test["network"][0].update(Rp=rl,Rd=rr,L=length,D=1.e-13)
                test["reymond"].update(initial_flow=q,inflow=[[0.,q],[1.,q]])
                test["solver"].update(max_cycles=3,creep=False,convection="parabolic",
                                      shear="parabolic",parabolic_area="instantaneous",
                                      friction_rule="conical")
                run(test)
                w=rows(out/"waveforms.csv")
                left=next(r for r in w if r["step"]=="128" and r["station"]=="0")
                actual=float(left["p_Pa"])-float(w[-1]["p_Pa"])
                visc=8.*test["blood"]["mu"]*length*q*(rl*rl+rl*rr+rr*rr)/(3.*math.pi*rl**3*rr**3)
                conv=2.*test["blood"]["rho"]*q*q*(rr**-4-rl**-4)/(3.*math.pi**2)
                check(abs(actual-visc-conv)<1.e-5,"conical pressure balance")
        test=model(128,8)
        test["network"][0].update(Rp=.012,Rd=.009)
        test["solver"].update(max_cycles=4,field_tolerance=1.e-5,write_interior=True)
        run(test)
        prev=rows(out/"waveforms.csv")
        test["solver"]["max_cycles"]=5
        run(test)
        nxt=rows(out/"waveforms.csv")
        log=rows(out/"cycles.csv")
        for key,field in (("area_m2","area"),("tau_Pa","stress"),("momentum_m4_s2","flux")):
            col=field+"_peak_change"
            check(log[0][col]=="","first field change")
            peak=0.
            for j in range(9):
                x=[float(r[key]) for r in prev[j::9]]
                y=[float(r[key]) for r in nxt[j::9]]
                ratio=max(abs(a-b) for a,b in zip(x,y,strict=True))/max(map(abs,x))
                peak=max(peak,ratio)
            check(abs(peak-float(log[-1][col]))<1.e-15,"last beat field change")
        test["solver"].update(max_cycles=75,cycle_tolerance=.5,write_interior=False)
        run(test)
        log=rows(out/"cycles.csv")
        good=[max(float(row[f+"_peak_change"]) for f in ("p","q"))<.5 and
              max(float(row[f+"_peak_change"]) for f in ("area","stress","flux"))<1.e-5
              for row in log[1:]]
        check(len(log)>5 and good[-2:]==[True,True] and not any(a and b for a,b in
              zip(good[:-2],good[1:-1],strict=True)),"field tolerance stopping")

        errors = []
        for m in (8,16,32,64):
            case=model(16*m,m)
            run(case)
            errors.append(harmonic(out,case))
        print("Reymond harmonic errors",errors)
        check(errors[-1]<.000012 and all(e>3.8*f for e,f in zip(errors,errors[1:])),
              "harmonic grid convergence")
        linear = model(1024,64)
        linear["solver"]["flow_history"]="linear"
        run(linear)
        baseline = harmonic(out,linear)
        print("linear flow history, finest grid",baseline)
        check(baseline<.00012 and 8.*errors[-1]<baseline,"quadratic history benefit")
        nodal = []
        for m in (8,16,32,64):
            case=model(16*m,m)
            case["solver"]["spatial"]="nodal"
            run(case)
            nodal.append(harmonic(out,case))
        print("nodal harmonic errors",nodal)
        check(nodal[-1]<.00005 and all(e>3.8*f for e,f in zip(nodal,nodal[1:])),
              "nodal harmonic convergence")
        for m in (4,5,9):
            case=model(160,m)
            case["network"][0]["Rd"]=.0032
            case["reymond"]["inflow"]=[[t,400.*q] for t,q in case["reymond"]["inflow"]]
            case["solver"].update(spatial="nodal",write_interior=True,max_cycles=4)
            run(case)
            nodal_residual(out,case)
            for shear,flux in [("parabolic","parabolic"),("womersley","parabolic"),
                               ("parabolic","womersley")]:
                case["solver"].update(shear=shear,convection=flux,parabolic_area="instantaneous")
                run(case)
                nodal_residual(out,case)
        for option in [dict(creep=False),dict(shear="parabolic"),
                       dict(creep=False, shear="parabolic", convection="parabolic")]:
            case=model(512,32)
            case["solver"].update(option)
            run(case)
            error=harmonic(out,case)
            print("reduced profile",option,error)
            check(error<.00006, "reduced profile harmonic response")

        # Both drive and material errors must preserve the last successful output.
        case = model(64,4)
        case["solver"]["max_cycles"]=2
        case["solver"]["junction"]="total_head"
        case["reymond"].pop("inflow")
        case["reymond"]["venous_pressure"]=0.
        case["reymond"]["heart"]=dict(elastance=[
            [0.,.08*MM*1.e6],[.4,2.6*MM*1.e6],[.7,.08*MM*1.e6],[1.,.08*MM*1.e6]])
        vessel=case["network"][0]
        vessel.update(Rp=.012,Rd=.010,L=.10,D=.004/MM,creep=.07,
                      compression=dict(epsilon=.1,alpha=.2,beta=1.,follow_Z=True))
        run(case)
        case["solver"].update(spatial="nodal")
        run(case)
        saved={p.name:p.read_bytes() for p in out.glob("*.csv")}
        cases = [
            ("solver",dict(field_tolerance=-1.),"field_tolerance"),
            ("solver",dict(field_tolerance=1.e-14,max_cycles=3,cycle_tolerance=100.),
             "worst field change"),
            ("solver",dict(spatial="wrong"),"spatial scheme"),
            ("solver",dict(parabolic_area="wrong"),"parabolic_area"),
            ("solver",dict(friction_rule="wrong"),"friction_rule"),
            ("solver",dict(friction_rule="conical"),"conical friction requires"),
            ("vessel",dict(M=3),"at least five stations"),
            ("solver",dict(extra=42),"unsupported key"),
            ("solver",dict(steps_per_cycle=1),"invalid resolution"),
            ("solver",dict(shear="none"),"shear profile"),
            ("solver",dict(convection="wu"),"convection profile"),
            ("solver",dict(flow_history="cubic"),"flow_history"),
            ("solver",dict(junction="invalid"),"junction"),
            ("solver",dict(observe=["v","v"]),"duplicate observation"),
            ("solver",dict(observe=["absent"]),"unknown Reymond"),
            ("solver",dict(max_cycles=3,cycle_tolerance=1.e-17),"tolerance not reached"),
            ("reymond",dict(inlet_node=1),"misplaced"),
            ("reymond",dict(inflow=[[0,0],[1,0]]),"exactly one"),
            ("reymond",dict(heart=dict(elastance=[[0,1],[1,3]])),"equal endpoint"),
            ("reymond",dict(heart=dict(elastance=[[0,0],[1,0]])),"elastance knot"),
            ("vessel",dict(M=0),"out of range"),
            ("vessel",dict(label="bad,comma"),"simple label"),
            ("vessel",dict(D=-1),"material"),
            ("vessel",dict(creep=-.1),"creep"),
            ("vessel",dict(external_pressure=1.e5),"area or compliance"),
            ("vessel",dict(compression=dict(epsilon=0.,alpha=1.,beta=0.,follow_Z=True)),
             "compression"),
        ]
        for section, updates, message in cases:
            test=copy.deepcopy(case)
            (test["network"][0] if section=="vessel" else test[section]).update(updates)
            run(test,message)
        print("Reymond CLI, time ledger, WK3, rejection and staging checks passed")



if __name__=="__main__":
    main(Path(sys.argv[1]).resolve())
