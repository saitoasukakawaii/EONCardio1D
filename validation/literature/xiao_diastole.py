"""Pressure estimate of Xiao, Alastruey and Figueroa (2014), Eq. (28).

This diagnostic is conditional on the simulated terminal flows. The periodic
initial pressure is solved analytically without matching any pressure sample.
"""
import math
import numpy as np


def constants(config):
    rho = config["blood"]["rho"]
    vessel, peripheral, conductance, weights = [], [], [], []
    for v in config["network"]:
        if v.get("radiusType", "linear") != "linear":
            raise ValueError("expected linearly tapered segments")
        law = v["reference_wave_speed"]
        # Eq. (19) integrated over the linear radius taper at A=Ad.
        # A/(rho c^2) = pi*r^(2+2b)/(rho*c_ref^2*r_ref^(2b)).
        p = 2.+2.*law["exponent"]
        a, b = v["Rp"], v["Rd"]
        if not all(math.isfinite(z) and z > 0. for z in
                   (a, b, rho, v["L"], law["speed"], law["radius"], p+1.)):
            raise ValueError("invalid taper data")
        if a == b:
            moment = a**p
        elif abs(b-a) < .01*a:
            # Stable divided difference for nearly uniform tubes.
            u = (b-a)/a
            moment = a**p*math.expm1((p+1)*math.log1p(u))/((p+1)*u)
        else:
            moment = (b**(p+1)-a**(p+1))/((p+1)*(b-a))
        vessel.append(math.pi*v["L"]*moment /
                      (rho*law["speed"]**2*law["radius"]**(p-2.)))
        if v.get("outletType") == "wk3":
            r1, r2, c = map(float, (v["R1"], v["R2"], v["Cc"]))
            if not all(math.isfinite(z) and z > 0. for z in (r1, r2, c)):
                raise ValueError("invalid RCR parameters")
            peripheral.append(c*r2/(r1+r2))
            conductance.append(1./(r1+r2))
            weights.append(c*r1*r2/(r1+r2))
            if float(v.get("Pout", 0.)) != 0.:
                raise ValueError("expected zero asymptotic pressure")
    if not conductance:
        raise ValueError("no terminal conductances")
    return 1./sum(conductance), sum(vessel), sum(peripheral), np.array(weights)


def periodic_pressure(t, qin, weighted_out, period, rt, ct):
    """Exact integrating factor per linear segment, including wrap-around.

    weighted_out = sum_j Cj R1j R2j/(R1j+R2j) Qj has volume units.
    """
    t, qin, weighted_out = (np.asarray(x, dtype=float) for x in (t, qin, weighted_out))
    if (t.ndim != 1 or len(t) < 2 or not t.shape == qin.shape == weighted_out.shape or
            not all(np.isfinite(x).all() for x in (t, qin, weighted_out)) or
            not all(math.isfinite(x) and x > 0. for x in (period, rt, ct, rt*ct))):
        raise ValueError("invalid Eq. (28) data")
    dt = np.diff(np.r_[t, t[0]+period])
    if np.any(dt <= 0.):
        raise ValueError("non-increasing or duplicate phases")
    tau = rt*ct
    x = dt/tau
    loss = -np.expm1(-x)
    ramp = np.where(x < .001, x*(.5+x*(-1./6.+x*(1./24.+x*(-1./120.+x/720.)))),
                    1.-loss/x)
    drive = rt*(loss*qin+ramp*(np.roll(qin, -1)-qin)
                + loss*(np.roll(weighted_out, -1)-weighted_out)/dt)
    # The periodic value at the first sample follows from one full period
    # starting at zero, divided by the fraction lost during that period.
    decay = np.exp(-(t[0]+period-np.r_[t[1:], t[0]+period])/tau)
    p = np.empty_like(t)
    p[0] = np.dot(decay, drive)/(-np.expm1(-period/tau))
    for i in range(1, len(p)):
        p[i] = p[i-1]+drive[i-1]-loss[i-1]*p[i-1]
    if not np.isfinite(p).all() or not math.isclose(p[-1]+drive[-1]-loss[-1]*p[-1],
                                                   p[0], abs_tol=1.e-7, rel_tol=1.e-11):
        raise ValueError("Eq. (28) did not close")
    return p


def estimates(config, t, traces):
    rt, cc, cp, weights = constants(config)
    q = traces["Ao1"]["Q"][:, 0]
    terminals = np.stack([traces[v["label"]]["Q"][:, 1] for v in config["network"]
                          if v.get("outletType") == "wk3"])
    args = config["solver"]["Period"], rt, cc+cp
    p = periodic_pressure(t, q, weights@terminals, *args)
    no_outlets = periodic_pressure(t, q, np.zeros_like(t), *args)
    return dict(RT=rt, conduit=cc, peripheral=cp, CT=cc+cp, tau=rt*(cc+cp)), p, no_outlets


def diagnostic(config, t, traces):
    stats, p, no_outlets = estimates(config, t, traces)
    # Use the minimum of the provided inlet waveform after systolic ejection.
    # Segment errors integrate over time via the duration represented by each
    # sample, including a possibly shorter output interval at the endpoint.
    period = config["solver"]["Period"]
    end = .3229
    late = end+(period-end)/3.
    dt = .5*(np.r_[t[1:], t[0]+period]-np.r_[t[-1]-period, t[:-1]])
    masks = {"systole": t < end, "diastole": t >= end, "late": t >= late}
    metrics = []
    for label in ("Ao4", "Ao10", "R_iliac"):
        measured = traces[label]["P"][:, 1]
        for phase, mask in masks.items():
            def error(prediction):
                return 100.*np.average(np.abs(prediction[mask]/measured[mask]-1.),
                                       weights=dt[mask])
            metrics.append(dict(segment=label, phase=phase, eq28_percent=error(p),
                                no_derivative_percent=error(no_outlets)))
    return stats, metrics
