"""Stationary total head and a separate continuous tapered-pipe solution.

Use only the standard library. The target areas, flows, and end heads
determine the material data, independently of the C++ wall inversion.
"""
import math
import sys

import dissection_cli as pair
import dissection_network_cli as net

RHO, LENGTH = 1060., .15
Q = (4.e-5, -1.8e-5)
AREA = (2.e-4, 1.5e-4)
INLET = (8350., 8250.)
TAPER = (.45, -.23)
PERIOD = .02


def model(n, mu, wall="sqrt", flap=4.e-9, *, network=False, continuous=False, variable=False):
    x = [LENGTH*(j/n)**(1. if continuous else 1.15) for j in range(n+1)]
    dx = [b-a for a, b in zip(x, x[1:])]
    y = [.5*(a+b)/LENGTH for a, b in zip(x, x[1:])]
    pressures, areas, heads, gammas = [], [], [], []
    for i, q in enumerate(Q):
        a = [AREA[i]*(1.-TAPER[i]*s-(.16 if not continuous and i == 0 and s >= .5 else 0.))
             for s in y]
        gamma = [2.+(s*(i+2) if variable else 0.) for s in y]
        if continuous:
            # Independent integral of H'=-8*pi*mu*Q/A(x)^2 with linear A.
            def exact(s):
                return INLET[i]-8.*math.pi*mu*q*LENGTH*s/(AREA[i]**2*(1.-TAPER[i]*s))
            h = [exact(s) for s in y]
            faces = [exact(v/LENGTH) for v in x]
        else:
            # Discrete equilibrium with one material jump. Stationary cell
            # heads differ from the two edge values by half the local drop.
            faces = [INLET[i]]
            h = []
            for width, area, g in zip(dx, a, gamma):
                loss = 2.*math.pi*(g+2.)*mu*width*q/area**2
                h.append(faces[-1]-.5*loss)
                faces.append(faces[-1]-loss)
        areas.append(a)
        heads.append(faces)
        gammas.append(gamma)
        pressures.append([v-.5*RHO*(q/area)**2 for v, area in zip(h, a)])
    tubes = []
    for i, name in enumerate("TF"):
        beta = [67500.*(1.+.12*s) if i == 0 else
                42000.*(1.+.22*(s if continuous else (s > .5))) for s in y]
        ref = []
        for j, p in enumerate(pressures[i]):
            z = (p-8000.)/beta[j]
            b = areas[i][j]-flap*(p-pressures[1-i][j])
            ref.append(b/(1.+2.*z if wall == "linear" else (1.+z)**2))
        bc = dict(type="flow", value=Q[i])
        tubes.append(dict(label=name, sn=1+2*i, tn=2+2*i, xLists=x, Pd=8000.,
                          Pinit=pressures[i], Qinit=Q[i], A0=ref, beta=beta,
                          gamma_profile=gammas[i] if variable else 2., inlet=bc, outlet=bc))
    definition = dict(trueLumen="T", falseLumen="F", flapCompliance=flap, wall=wall)
    if network:
        # A tap to a pressurized blind branch and a conducting ordinary
        # artery downstream of the TL. No pressure conditions at internal nodes.
        k = n//2
        definition["taps"] = [dict(face=k, trueNode=6)]
        tubes.append(dict(label="blind", sn=6, tn=7, M=3, L=.027, A0=1.e-4, beta=6.e4,
                          Pd=heads[0][k], outlet="wall"))
        outlet = tubes[0].pop("outlet")
        a = [1.3e-4, 1.5e-4, 1.9e-4, 1.8e-4, 2.1e-4]
        h, pressure = heads[0][-1], []
        for area in a:
            loss = 8.*math.pi*mu*Q[0]*.01/area**2
            pressure.append(h-.5*loss-.5*RHO*(Q[0]/area)**2)
            h -= loss
        ref = [v/(1.+(p-8000.)/72000.)**2 for v, p in zip(a, pressure)]
        tubes.append(dict(label="D", sn=2, tn=5, L=.05, M=5, A0=ref, beta=72000., Pd=8000.,
                          gamma_profile=2., Pinit=pressure, Qinit=Q[0], outlet=outlet))
    return dict(solver=dict(scheme="dissection", reconstruction="total_head", Period=PERIOD,
                            cycles=1, Ccfl=.4, OUTPUTNSTEP=1000000),
                outputDir="results-dissection", blood=dict(rho=RHO, mu=mu),
                dissection=dict(pairs=[definition]) if network else definition, network=tubes)


def wall_history(cfg):
    # Match only the steady resistance used to manufacture the solution.
    # Any stable pole set should have zero memory correction at equilibrium.
    cfg["solver"]["wall_friction"] = "zielke"
    for tube in cfg["network"]:
        gamma = tube.pop("gamma_profile", None)
        if isinstance(gamma, list):
            tube["wall_kernel"] = [dict(resistance_ratio=(g+2.)/4., perimeter_ratio=1.3,
                                         modes=[[27., 2.], [64., 1.]]) for g in gamma]
    return cfg


def errors(cfg):
    network = "pairs" in cfg["dissection"]
    values = {}
    if network:
        result = net.run(cfg)
        for r in result["fields"]:
            values[r["vessel"], r["cell"], r["time_s"]] = (r["p_Pa"], r["Q_m3_s"])
    else:
        states, _, _ = pair.run(cfg)
        for r in states:
            for i in "TF":
                values[i, r["cell"], r["time_s"]] = (r["p_"+i+"_Pa"], r["Q_"+i+"_m3_s"])
    return [max(abs(variables[k]-values[name, cell, 0.][k])
                for (name, cell, t), variables in values.items() if t == PERIOD) for k in (0, 1)]


def check(full):
    for network in (False, True):
        for wall in ("linear", "sqrt"):
            for mu, variable in ((0., False), (.0035, True)):
                for order in (1, 2):
                    for c in ((0., 4.e-9, 8.e-9) if full else (4.e-9,)):
                        cfg = model(20, mu, wall, c, network=network, variable=variable)
                        cfg["solver"]["order"] = order
                        dp, dq = errors(cfg)
                        if dp > 1.e-7 or dq > 2.e-16:
                            raise AssertionError(("moving equilibrium", network, wall, mu, order, c, dp, dq))
    for network in (False, True):
        for variable in (False, True):
            for n in ((20, 80) if full else (20,)):
                cfg = wall_history(model(n, .0035, network=network, variable=variable))
                dp, dq = errors(cfg)
                print("history", network, variable, n, dp, dq, flush=True)
                if dp > 1.e-7 or dq > 2.e-16:
                    raise AssertionError(("wall-history equilibrium", network, variable, dp, dq))
    for wall in ("sqrt", "linear"):
        previous = None
        for n in ((10, 20, 40, 80, 160) if full else (10, 20, 40, 80)):
            err = errors(model(n, .0035, wall, continuous=True))
            print("continuous", wall, n, err, flush=True)
            if previous and any(x*3.2 > y for x, y in zip(err, previous)):
                raise AssertionError("taper refinement")
            if n == 80 and (err[0] > .001 or err[1] > 1.2e-11):
                raise AssertionError("taper accuracy")
            previous = err
    for mu in (0., .0035):
        cfg = model(80, mu)
        after = errors(cfg)
        del cfg["solver"]["reconstruction"]
        print("discrete step, viscosity", mu, "pressure", errors(cfg), "total head", after, flush=True)
        cfg["solver"]["reconstruction"] = "other"
        pair.run(cfg, "pressure or total_head")


if __name__ == "__main__":
    check("--full" in sys.argv[2:])
