"""Mean-flow and compliance calculations for the systemic network.

Fossan et al. (2018) §§2.4.1 and A.5. SI throughout. Static pressure is
linear along each segment in the quadrature, and the *total* pressure is
shared at a junction unless the static-pressure control is requested.
"""
from dataclasses import dataclass, replace
import math

from fossan_source import CVP, GAMMA, K1, K2, K3, MMHG, MU, PD, RHO, endpoints, require

PROXIMAL = frozenset((1, 2, 3, 4, 5, 14, 15, 18, 19, 27, 28))


def multiplier(i, stiff):
    return (2.5 if i in PROXIMAL else 1.5) if stiff else 1.


@dataclass(frozen=True)
class Mean:
    q: float
    pin: float
    pout: float
    resistance: float
    compliance: float
    impedance: float   # rho c / A at outlet, Eq. 2.12


def steady(segments, inflow, stiff=False, dynamic=True, order=16):
    """Picard solve of Eqs. 2.3 and 2.7, including flow reversal and joins.

    At each iteration freeze the pressure-dependent viscous resistance and
    the kinetic heads. Eliminate terminal RCRs, leaving one unknown total
    head per internal node and inlet. Close all four loops simultaneously.
    """
    import numpy as np
    require(math.isfinite(inflow) and inflow > 0 and order >= 2, "invalid steady controls")
    pairs = endpoints(segments)
    ids = sorted(segments)
    ss = [segments[i] for i in ids]
    active = sorted({sn for sn, _ in pairs.values()})
    n, size = len(ids), len(active)
    incidence = np.zeros((size, n))
    terminal = np.zeros(n, dtype=bool)
    load = np.zeros(n)
    for k, i in enumerate(ids):
        sn, tn = pairs[i]
        incidence[active.index(sn), k] = 1.
        terminal[k] = tn not in active
        require(terminal[k] == bool(ss[k].rcr), f"unmatched load {i}")
        if terminal[k]:
            load[k] = sum(ss[k].rcr[:2])
            require(math.isfinite(load[k]) and load[k] > 0, f"invalid resistance {i}")
        else:
            incidence[active.index(tn), k] = -1.
    source = np.zeros(size)
    source[active.index(pairs[1][0])] = inflow
    x, weights = np.polynomial.legendre.leggauss(order)
    x = np.r_[0., .5*(x+1), 1.]
    w = np.r_[0., .5*weights, 0.]
    length = np.array([s.length for s in ss])
    rad = np.sqrt(np.array([(1-x)*s.rp**2+x*s.rd**2 for s in ss]))
    beta = (4/3)*(K1*np.exp(K2*rad)+K3)*np.array([multiplier(i, stiff) for i in ids])[:, None]
    pin = pout = np.full(n, PD)
    flow = np.zeros(n)
    for _ in range(80):
        pressure = pin[:, None]*(1-x)+pout[:, None]*x
        radius_ratio = 1+(pressure-PD)/beta
        require(np.all(radius_ratio > 0), "steady state left the positive tube-law branch")
        area = np.pi*(rad*radius_ratio)**2
        resistance = 2*(GAMMA+2)*np.pi*MU*length*((area**-2)@w)
        kinetic_in = .5*RHO*(flow/area[:, 0])**2*dynamic
        kinetic_out = .5*RHO*(flow/area[:, -1])**2*dynamic
        offset = kinetic_in+np.where(terminal, CVP, -kinetic_out)
        conductance = 1./(resistance+load)
        mat = incidence*conductance
        heads = np.linalg.solve(mat@incidence.T, source+mat@offset)
        q = (incidence.T@heads-offset)*conductance
        p0 = incidence.clip(min=0).T@heads-kinetic_in
        p1 = p0-q*resistance
        if (max(abs(p0-pin).max(), abs(p1-pout).max()) < 1e-7
                and abs(q-flow).max() < 1e-14):
            break
        pin, pout, flow = p0, p1, q
    else:
        raise ValueError("steady Picard iteration failed to converge")
    require(abs(incidence@q-source).max() < 2e-14 and
            abs((p1-CVP-q*load)[terminal]).max() < 1e-6, "steady mass or terminal closure failed")
    c2 = beta*radius_ratio/(2*RHO)
    cv = length*((area/(RHO*c2))@w)
    z = RHO*np.sqrt(c2[:, -1])/area[:, -1]
    return {i: Mean(*map(float, values)) for i, values in
            zip(ids, zip(q, p0, p1, resistance, cv, z))}


def rescale(segments, ratio, compliance=1.):
    """Appendix A.10 operates on R1+R2 while R1 stays fixed."""
    require(min(ratio, compliance) > 0 and math.isfinite(ratio+compliance), "invalid RCR scaling")
    out = dict(segments)
    for i, s in segments.items():
        if s.rcr:
            z, r, c = s.rcr
            new_r = ratio*(z+r)-z
            require(new_r > 0, f"non-positive distal resistance at {i}")
            out[i] = replace(s, rcr=(z, new_r, c*compliance))
    return out


def peripheral(segments, inflow, stiff, target_mmhg, iterations=4):
    values = []
    ratio = 1.
    for _ in range(iterations):
        state = steady(segments, inflow, stiff)
        pressure = state[1].pin/MMHG
        values.append(pressure)
        factor = target_mmhg/pressure
        segments = rescale(segments, factor)
        ratio *= factor
    values.append(steady(segments, inflow, stiff)[1].pin/MMHG)
    return segments, ratio, values


def ageing(segments, inflow):
    """Eqs. A.9–A.12. No time-dependent pressure data are used for tuning."""
    baseline = steady(segments, inflow)
    adjusted, ratio, pressures = peripheral(segments, inflow, True, 110.)
    state = steady(adjusted, inflow, True)
    cw = sum(s.rcr[2] for s in segments.values() if s.rcr)
    cv = sum(v.compliance for v in baseline.values())
    cv_stiff = sum(v.compliance for v in state.values())
    wk_ratio = (.5*(cw+cv)-cv_stiff)/cw
    modified = rescale(adjusted, 1., wk_ratio)
    return modified, dict(r_factor=ratio, c_factor=wk_ratio, cv=cv, cw=cw, cv_stiff=cv_stiff,
                          cw_stiff=cw*wk_ratio, mean_inlet_mmhg=pressures)
