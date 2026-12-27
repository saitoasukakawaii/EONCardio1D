"""Physical checks common to STARFiSh nodal fields and native FV output."""
from collections import defaultdict
from dataclasses import dataclass
import math
import numpy as np

from fossan_network import FULL_CELLS, sample_indices
from fossan_source import GAMMA, K1, K2, K3, MU, PD, RHO, T, fields, require

# Keep the source-free field diagnostics usable with the system NumPy in CI.
trapezoid = np.trapezoid if hasattr(np, "trapezoid") else np.trapz


@dataclass(frozen=True)
class Wave:
    x: np.ndarray
    p: np.ndarray
    q: np.ndarray
    a: np.ndarray

    def at(self, field, station):
        y = getattr(self, field)
        if station in ("in", "out"):
            return y[:, 0 if station == "in" else -1]
        require(station == "mid", "invalid station")
        j = len(self.x)//2
        return y[:, j] if len(self.x) % 2 else .5*(y[:, j-1]+y[:, j])

    def head(self, col):
        return self.p[:, col]+.5*RHO*(self.q[:, col]/self.a[:, col])**2


def wall(wave, rp, rd, k1=K1, k2=K2, k3=K3, profile="linear_area"):
    """Reconstruct pressure at every time and location independently."""
    require(np.all(np.diff(wave.x) > 0) and wave.x[0] == 0 and np.all(wave.a > 0)
            and all(np.all(np.isfinite(y)) for y in (wave.p, wave.q, wave.a)), "invalid field")
    u = wave.x/wave.x[-1]
    if profile == "linear_area":
        r = np.sqrt(rp**2*(1-u)+rd**2*u)
    elif profile == "linear":
        r = rp*(1-u)+rd*u
    else:
        require(profile == "exponential", "unknown taper")
        r = rp*(rd/rp)**u
    scale = (4./3.)*(k1*np.exp(k2*r)+k3)
    expected = PD+scale*(np.sqrt(wave.a/np.pi)/r-1.)
    return float(abs(wave.p-expected).max())


def reference(file, segments):
    context = file["VascularNetwork"]
    clock = context["simulationTime"][:].astype(float)
    dt = float(context.attrs["dt"])
    require(len(clock) == 480 and np.array_equal(clock, (np.arange(480)*89*dt).astype("f4")),
            "unexpected archived times")
    waves = {}
    max_wall = 0.
    volume = np.zeros_like(clock)
    for i, group in fields(file).items():
        s = segments[i]
        n = int(group.attrs["N"])
        # HDF metadata stores L/N. In classVessel.py the N physical nodes
        # *include* both endpoints. The pressure/area identity checks this.
        require(group.attrs["length"] == s.length and
                math.isclose(group.attrs["dz"], s.length/n, rel_tol=1e-12), f"wrong length {i}")
        values = [group[k+"sol"][:].astype(float) for k in "PQA"]
        require(all(v.shape == (480, n) for v in values), f"wrong array shape {i}")
        w = Wave(np.linspace(0., s.length, n), *values)
        max_wall = max(max_wall, wall(w, s.rp, s.rd))
        volume += trapezoid(w.a, w.x)
        waves[i] = w
    recorded = context["arterialVolume"][:].astype(float)
    # The first volume slot in this fixture is zero despite nonzero Asol.
    volume_gap = float(abs(volume[1:]-recorded[1:]).max())
    require(max_wall < .012 and recorded[0] == 0. and volume_gap < 1e-9, "HDF field inconsistency")
    return clock, waves, dict(dt_s=dt, snapshots=len(clock), nodes=sum(len(w.x) for w in waves.values()),
                              wall_pa=max_wall, initial_volume_m3=float(volume[0]),
                              initial_slot_m3=float(recorded[0]), volume_gap_m3=volume_gap)


def clock_grid(settings):
    period = settings["Period"]
    steps = round(period/settings["dt"])
    stride = settings["OUTPUTNSTEP"]
    n = settings["cycles"]
    require(steps % stride == 0 and settings["outputCycles"] == n-2, "expected two whole cycles")
    return np.arange((n-2)*steps+stride, n*steps+1, stride)*(period/steps)


def native(path, cfg):
    """Read the two final cycles, checking all times, coordinates and fields."""
    clock = clock_grid(cfg["solver"])
    waves = {}
    max_wall = 0.
    drifts = dict(p=0., q=0., a=0.)
    for v in cfg["network"]:
        label = v["label"]
        centres = (np.array(sample_indices(v))+.5)*v["L"]/v["M"]
        faces = np.array([0., v["L"]])

        def read(field, xx):
            file = path/"results"/f"{label}_{field}.dat"
            data = np.loadtxt(file)
            require(data.shape == (len(clock)*len(xx), 3), f"missing samples in {file}")
            t, x, y = data.reshape(len(clock), len(xx), 3).transpose(2, 0, 1)
            require(abs(t-clock[:, None]).max() < 1e-13 and abs(x-xx).max() < 1e-15,
                    f"wrong time or station in {file}")
            return y

        values = []
        for key in "PQA":
            left, right = read(key+"face", faces).T
            data = np.column_stack((left, read(key, centres), right))
            before, after = np.split(data, 2)
            drifts[key.lower()] = max(drifts[key.lower()], float(abs(after-before).max()))
            values.append(data)
        w = Wave(np.r_[0., centres, v["L"]], *values)
        max_wall = max(max_wall, wall(w, v["Rp"], v["Rd"], v["ff1"], v["ff2"], v["ff3"],
                                      v["radiusType"]))
        waves[label] = w
    require(max_wall < 1e-7, "native pressure and area inconsistent")
    return clock, waves, dict(wall_pa=max_wall, period_pa=drifts["p"], period_m3_s=drifts["q"],
                              period_m2=drifts["a"])


def junctions(pairs, waves, exclude=None):
    """Mass and total head at all recorded times, including cerebral mergers."""
    links = defaultdict(list)
    for i, (sn, tn) in pairs.items():
        links[sn].append((waves[i], 0))
        links[tn].append((waves[i], -1))
    flow = head = 0.
    for node, ports in links.items():
        if len(ports) == 1:
            continue
        balance = sum(w.q[:, j]*(1 if j == 0 else -1) for w, j in ports)
        flow = max(flow, float(np.max(abs(balance))))
        if node != exclude:
            head = max(head, float(np.ptp([w.head(j) for w, j in ports], axis=0).max()))
    return dict(junction_m3_s=flow, junction_pa=head)


def cycle(t, y, end, period=T):
    """Clip exactly, linearly taking both endpoints from surrounding observations."""
    start = end-period
    require(start >= t[0]-1e-12 and end <= t[-1]+1e-12 and np.all(np.diff(t) > 0),
            "incomplete or nonmonotone cycle")
    grid = np.r_[start, t[(t > start+1e-12) & (t < end-1e-12)], end]
    return grid, np.interp(grid, t, y)


def mean(t, y, end, period=T):
    x, f = cycle(t, y, end, period)
    return float(trapezoid(f, x)/period)


def momentum(t, wave, end, finite_volume, period=T):
    """Cycle-averaged velocity equation, in Pa. No division by signed mean flow.

    Delta H = rho * integral(du/dt) + 2*pi*(gamma+2)*mu * integral(Q/A^2).
    FV integration uses all cell centres, never the faces as extra cells.
    STARFiSh nodal fields use the trapezoid rule including both endpoints.
    """
    if finite_volume:
        m = len(wave.x)-2
        require(np.allclose(wave.x[1:-1], (np.arange(m)+.5)*wave.x[-1]/m, rtol=1e-13, atol=0.),
                "missing cells in FV momentum audit")

    def integral(y):
        if finite_volume:
            return y[:, 1:-1].mean(axis=1)*wave.x[-1]
        return trapezoid(y, wave.x)

    velocity = integral(wave.q/wave.a)
    flux = integral(wave.q/wave.a**2)
    head = mean(t, wave.head(0)-wave.head(-1), end, period)
    inertia = RHO*(np.interp(end, t, velocity)-np.interp(end-period, t, velocity))/period
    friction = 2*math.pi*(GAMMA+2)*MU*mean(t, flux, end, period)
    flow = mean(t, wave.at("q", "mid"), end, period)
    return dict(mean_ml_s=flow*1e6, head_pa=head, acceleration_pa=float(inertia),
                viscous_pa=friction, residual_pa=float(head-inertia-friction))


def short_branches(key, t, waves, period=T):
    ref = key == "archive"
    end = 3*T if ref else t[-1]
    return [dict(run=key, vessel=i, samples=len(waves[i if ref else f"v{i}"].x)-(0 if ref else 2),
                 **momentum(t, waves[i if ref else f"v{i}"], end, not ref, period))
            for i in sorted(FULL_CELLS)]
