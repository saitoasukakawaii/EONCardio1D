"""ADAVN supplement S7/S8 on split vessel ends, Eqs 19–23 and 40–42.

The reduced network uses mmHg, mL and seconds. The gate sees the last accepted
pressure during one macro step. With that gate frozen, solve the inertial and
Bernoulli terms implicitly, including pressure feedback from all devices.
"""

import numpy as np
from cases import MM, check, read

CGS = 10 * MM
ICP = 14665.42 / CGS


def split(src, veins, nodes, first):
    path = src / "venous_devices_S7_S8.csv"
    check(path, "59dd4426b15727bfb5e782c0f92d548de47a7e56d005cb67461f9ddb69fb5db0")
    by_line = {v["source_line"]: v for v in veins}
    redirect = {}
    devices = []
    for j, v in enumerate(read(path)):
        shared = int(v["shared_node"])
        radii = []
        for side in ["up", "down"]:
            vessel = by_line[v[side + "stream_csv_line"]]
            end = 1 if int(v[side + "_sign"]) == -1 else 2
            if int(vessel["first_node" if end == 1 else "second_node"]) != shared:
                raise ValueError("device sign or end")
            radii.append(float(vessel[f"r{end}_m"]) * 100)
        # Move only the downstream limb onto a new pressure node.
        redirect[(v["downstream_csv_line"], shared)] = first + j
        amax = np.pi * np.mean(np.square(radii))
        devices.append(
            (nodes[shared], first + j, v["kind"] == "Starling", amax, sum(radii))
        )
    if len({d[0] for d in devices}) != 83 or sum(d[2] for d in devices) != 53:
        raise ValueError("venous devices")
    return redirect, devices


def gates(starling, g, pu, pd, dt):
    dp = np.where(starling, pd - ICP, pu - pd) * CGS
    rate = np.where(starling, 0.01, np.where(dp >= 0, 0.1, 0.03))
    target = (dp >= 0).astype(float)
    return g + (target - g) * (-np.expm1(-dt * rate * np.abs(dp)))


class Devices:
    def __init__(self, devices, lu, size, dt):
        a, b, is_sr, area, length = np.array(devices).T
        self.a, self.b = a.astype(int), b.astype(int)
        self.sr = is_sr.astype(bool)
        self.dt, self.area, self.length = dt, area, length
        self.g = np.ones(len(a))
        self.q = np.zeros(len(a))
        incidence = np.zeros((size, len(a)))
        index = np.arange(len(a))
        incidence[self.a, index] = 1
        incidence[self.b, index] = -1
        # Responses per unit device flow. Re-use a single sparse factorization.
        self.response = np.ascontiguousarray(lu.solve(incidence))
        self.up, self.down = self.response[self.a], self.response[self.b]
        self.residual = 0.0
        self.iterations = 0
        self.low = self.g.copy()
        self.high = self.g.copy()

    def step(self, last, free):
        g = gates(self.sr, self.g, last[self.a], last[self.b], self.dt)
        # No minimum area is supplied for S7/S8. Use a specified numerical floor.
        area = self.area * (1e-6 + (1 - 1e-6) * g)
        inert = 1.04 * self.length / (CGS * area * self.dt)
        loss = 1.04 / (2 * CGS * area**2)
        w = np.where(self.sr, g, 1.0)
        source = free[self.a] - w * free[self.b] - (1 - w) * ICP
        mat = self.up - w[:, None] * self.down
        # Start with the uncoupled signed quadratic root.
        rhs = source + inert * self.q
        q = 2 * rhs / (inert + np.sqrt(inert**2 + 4 * loss * abs(rhs)))
        diag = np.diag_indices(len(q))
        for it in range(24):
            r = mat @ q + inert * (q - self.q) + loss * abs(q) * q - source
            err = np.max(np.abs(r) / (1 + np.abs(source) + inert * np.abs(self.q)))
            if err < 1e-10:
                break
            jac = mat.copy()
            jac[diag] += inert + 2 * loss * abs(q)
            q -= np.linalg.solve(jac, r)
        else:
            raise RuntimeError("venous junction Newton failure")
        self.residual = max(self.residual, err)
        self.iterations = max(self.iterations, it)
        self.low = np.minimum(self.low, g)
        self.high = np.maximum(self.high, g)
        self.g, self.q = g, q
        return free - self.response @ q

    def report(self):
        return dict(
            max_scaled_residual=float(self.residual),
            max_iterations=self.iterations,
            icp_fixed_mmHg=ICP,
            area_floor_fraction=1e-6,
            valves=int((~self.sr).sum()),
            starling=int(self.sr.sum()),
            min_valve_open=float(min(self.low[~self.sr])),
            min_starling_open=float(min(self.low[self.sr])),
        )
