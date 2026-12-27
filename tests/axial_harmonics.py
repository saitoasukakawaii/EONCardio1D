#!/usr/bin/env python3
"""End-to-end small-signal wave transmission through a tube and a WK3 load."""
import argparse
import cmath
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


RHO, MU, R, H, E = 1060., .004, .003, .0003, 600000.
A0, L, PERIOD = math.pi*R**2, .24, .5
C0 = math.sqrt(E*H/(1.5*RHO*R))
RP, RD, CAP = 1.4e8, 3.5e8, 4.e-10
CYCLES, SAMPLES = 8, 128
HARMONICS = {1: 1., 4: .5}
SITES = (.25,.5,.75)
FIELDS = ("P","U","WSS")


def womersley_f(alpha):
    # Eq. (9) of doi:10.1002/cnm.70104. Sum 2J1(lambda)/lambda
    # and J0(lambda) independently of the native history approximation.
    # lambda^2 = -i alpha^2. The series is for this modest alpha range only.
    if not 0. < alpha <= 16.:
        raise ValueError("Bessel series outside benchmark range")
    term = numerator = denominator = 1.+0j
    for j in range(1,80):
        term *= .25j*alpha**2/(j*j)
        denominator += term
        numerator += term/(j+1)
        if abs(term) < 1.e-17:
            return numerator/denominator
    raise ArithmeticError("Bessel series did not converge")


def reference(j, x, amplitude, model, phi=0.):
    """Complex peak amplitudes, exp(+i omega t), axial Q positive downstream."""
    omega = 2.*math.pi*j/PERIOD
    alpha = R*math.sqrt(omega*RHO/MU)
    if model == "womersley":
        f = womersley_f(alpha)
        drag = 1j*omega*f/(1.-f)
    elif model == "quasi_steady":
        drag = 8.*MU/(RHO*R*R)
    else:
        raise ValueError("unknown wall friction")
    factor = cmath.sqrt(1.+drag/(1j*omega))
    # Linear Kelvin-Voigt tube law. The load sees the total pressure.
    speed = C0*cmath.sqrt(1.+1j*omega*phi/E) if phi else C0
    wave = omega/speed*factor
    z0 = RHO*speed/A0*factor
    load = RP + RD/(1.+1j*omega*CAP*RD)
    qin = -1j*A0*amplitude*HARMONICS[j]
    qout = qin/(cmath.cos(wave*L)+1j*load/z0*cmath.sin(wave*L))
    c,s = cmath.cos(wave*(L-x)),1j*cmath.sin(wave*(L-x))
    p = (load*c+z0*s)*qout
    u = (c+load/z0*s)*qout/A0
    return dict(P=p,U=u,WSS=RHO*R/2.*drag*u,A=A0*p/(RHO*speed**2))


def configure(cells, model, amplitude, timing):
    steps = 32*cells
    vessel = dict(label="tube",sn=1,tn=2,L=L,M=cells,R0=R,E=E,h0=H,Pd=0.,Pinit=0.,
                  wellBalancedArtery=True,reconstruction="mc",gamma_profile=2,
                  inlet="Q",outletType="wk3",R1=RP,R2=RD,Cc=CAP,Pout=0.,
                  wk3_integration="exponential_mean",outputIndex=list(SITES))
    vessel["inlet file"] = "input.dat"
    if timing:
        vessel["inlet_sampling"] = timing
    solver = dict(Period=PERIOD,cycles=CYCLES,outputCycles=CYCLES-3,Ccfl=.6,
                  nsteps=steps,OUTPUTNSTEP=steps//SAMPLES,wall_friction=model,
                  momentum_profile="womersley" if model=="womersley" else "plug")
    cfg = dict(project_name="axial",blood=dict(rho=RHO,mu=MU,sigma=.5),solver=solver,
               network=[vessel],write_results=list(FIELDS),outputDir="results")
    rows = []
    for k in range(2*steps+1):
        phase = k/(2*steps)
        flow = A0*amplitude*sum(scale*math.sin(2.*math.pi*j*phase)
                                for j,scale in HARMONICS.items())
        rows.append((PERIOD*phase, 0. if k==2*steps else flow))
    return cfg, rows


def run(executable, root, cells, model, amplitude=.003, timing=None, wall=None):
    root.mkdir(parents=True, exist_ok=False)
    cfg, inlet = configure(cells,model,amplitude,timing)
    if wall:
        phi, ends = wall
        cfg["network"][0].update(viscoelastic_model="kelvin_voigt", phi_visco=phi,
                                 viscoelastic_boundary=ends)
        cfg["solver"].update(output_precision="roundtrip", output_cycle_end=True, OUTPUTNSTEP=1)
        cfg["write_results"].append("A")
    (root/"case.yaml").write_text(json.dumps(cfg,indent=2))
    (root/"input.dat").write_text("".join(f"{t:.17g} {q:.17g}\n" for t,q in inlet))
    with (root/"run.log").open("x") as log:
        subprocess.run([executable,"-i","case.yaml"],cwd=root,stdout=log,check=True,timeout=120,
                       env={**os.environ, "OMP_NUM_THREADS":"1","OMP_DYNAMIC":"FALSE"})
    return analyze(root,cells,model,amplitude,wall)

def analyze(root, cells, model, amplitude, wall=None):
    # The discrete strain-rate transfer needs a record at every time
    # step. A decimated trace aliases unresolved pressure harmonics.
    samples = 32*cells if wall else SAMPLES
    count = len(SITES)
    xs = [L*(math.floor(cells*site)+.5)/cells for site in SITES]
    result = {"cells":cells, "steps_per_cycle":32*cells, "amplitude_m_s":amplitude,
              "friction":model, "periodic_l2":0., "channels":[]}
    phi, ends = wall or (0., None)
    if wall:
        result.update(phi_pa_s=phi,viscoelastic_boundary=ends)
    for field in (FIELDS+("A",) if wall else FIELDS):
        raw = (root/"results"/f"tube_{field}.dat").read_text().splitlines()
        if len(raw)!=(3*samples+int(not wall))*count:
            raise ValueError(f"{field} incomplete time series")
        series = [[] for x in xs]
        for k,row in enumerate(raw):
            t,x,value = map(float,row.split())
            expected = PERIOD*(CYCLES-3+(k//count+int(bool(wall)))/samples)
            if not (abs(t-expected)<=5.1e-11 and abs(x-xs[k%count])<=5.1e-11 and
                    math.isfinite(value)):
                raise ValueError(f"{field} coordinates, times or values")
            if wall or k>=count:
                series[k%count].append(value-A0 if field=="A" else value)
        for x,y in zip(xs,series):
            for offset in (samples,2*samples):
                d2 = sum((y[k]-y[k-samples])**2 for k in range(offset,offset+samples))
                y2 = sum(v*v for v in y[offset:offset+samples])
                result["periodic_l2"] = max(result["periodic_l2"],math.sqrt(d2/y2))
            for j in HARMONICS:
                value = 2.*sum(v*cmath.exp(-2j*math.pi*j*k/samples)
                               for k,v in enumerate(y[-samples:],1))/samples
                exact = reference(j,x,amplitude,model,phi)[field]
                ratio = value/exact
                result["channels"].append(dict(field=field,x_m=float(x),hz=j/PERIOD,
                    numerical=[float(value.real),float(value.imag)],
                    reference=[float(exact.real),float(exact.imag)],
                    phase_deg=math.degrees(cmath.phase(ratio)),
                    amplitude_relative=float(abs(ratio)-1.),complex_relative=float(abs(ratio-1.))))
    for key in ("phase_deg","amplitude_relative","complex_relative"):
        result["max_"+key] = max(abs(c[key]) for c in result["channels"])
    return result


def verify(executable, directory):
    # Independently evaluated Bessel ratios (SciPy jv at i^(3/2)*alpha).
    for j, exact in ((1,.2594716539121267-.22378854000005186j),
                     (4,.1293160778737437-.12068843894577304j)):
        alpha = R*math.sqrt(2.*math.pi*j*RHO/(PERIOD*MU))
        if abs(womersley_f(alpha)-exact)>2.e-14:
            raise ArithmeticError("Bessel reference mismatch")
    cases = {}
    for model, timing in (("quasi_steady","end"),("quasi_steady","midpoint"),
                          ("quasi_steady","mean"),("womersley",None)):
        label = model+"-"+(timing or "automatic")
        runs = []
        for cells in (20,40,80):
            out = directory / f"{label}-{cells}"
            row = run(executable,out,cells,model,timing=timing)
            runs.append(row)
            print(label, cells, "worst complex error",row["max_complex_relative"],
                  "phase (deg)",row["max_phase_deg"], file=sys.stderr)
        legacy = timing=="end"
        limit, phase = (.01,.5) if legacy else (.001,.1)
        passed = (all(r["periodic_l2"]<1.e-4 for r in runs) and
                  all(r["max_complex_relative"]>s["max_complex_relative"]
                      for r,s in zip(runs,runs[1:])) and
                  runs[-1]["max_complex_relative"]<limit and runs[-1]["max_phase_deg"]<phase)
        cases[label] = {"runs":runs,"complex_limit":limit,"phase_limit_deg":phase,"pass":passed}
    worst = 0.
    for end,mid in zip(cases["quasi_steady-end"]["runs"], cases["quasi_steady-midpoint"]["runs"]):
        dt = PERIOD/end["steps_per_cycle"]
        for a,b in zip(end["channels"],mid["channels"]):
            advance = a["phase_deg"]-b["phase_deg"]
            worst = max(worst,abs(advance-180.*a["hz"]*dt))
    # Default timing must also match when explicitly selected, including
    # the Womersley path, which used to shift the whole network clock.
    for model,default,explicit in (("quasi_steady","end",None),("womersley","automatic","midpoint")):
        other = directory / f"{model}-control"
        run(executable,other,20,model,timing=explicit)
        original = directory / f"{model}-{default}-20"
        for field in FIELDS:
            name = f"results/tube_{field}.dat"
            if (original/name).read_bytes() != (other/name).read_bytes():
                raise ValueError(f"changed default {model} sampling")
    return {"scope":"Synthetic small-amplitude tube, 3 cell centers, 2 harmonics, RCR",
            "reference":"10.1002/cnm.70104, Eqs. 4–9","periodic_limit":1.e-4,
            "worst_half_step_shift_error_deg":worst,
            "cases":cases, "pass":worst<.002 and all(c["pass"] for c in cases.values())}


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable",type=Path)
    p.add_argument("--keep",type=Path,help="keep configurations and time series under new run directories")
    p.add_argument("--out",type=Path,help="save all complex amplitudes in JSON")
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        report = verify(args.executable.resolve(),args.keep or Path(tmp))
    if args.out:
        args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("worst half-step shift error (deg)",report["worst_half_step_shift_error_deg"])
    raise SystemExit(0 if report["pass"] else 1)
