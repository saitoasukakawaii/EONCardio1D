"""Fast checks with synthetic data, no external trajectories or author downloads."""

import argparse
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

from periodic import admittance, solve
from pw import observation_sites
from venous import CGS, Devices, ICP, gates


def test_ac(exe):
    # Independent first-order system exponential for a uniform tube.
    L, r, h, e, k, mu, rho = 0.1, 0.003, 0.0003, 4e5, 3000.0, 0.004, 1040.0
    rp, rd, cap = 4e8, 3e9, 4e-10
    response = admittance(
        exe, [[L, r, r, h, h, e, e, k, k, mu]], [[rp, rd, cap]], rho, 1.0, 8, 5
    )
    pressure, flow, _, _ = solve(np.array([[0, 1]]), np.array([1]), 0, response)
    for j in range(9):
        s = 2j * np.pi * j
        z = 8 * mu / (np.pi * r**4) + s * rho / (np.pi * r * r)
        y = s * 2 * np.pi * r**3 / (h * (e + s * k))
        M = expm(np.array([[0, z], [y, 0]]) * L)
        p, q = M @ [rp + rd / (1 + s * rd * cap), 1]
        np.testing.assert_allclose(pressure[j, 0], p / q, rtol=1e-10)
        np.testing.assert_allclose(flow[j, 0], 1, rtol=1e-10)
    print("PASS: 9 analytical impedance and flow comparisons")


def test_dc(exe):
    # Trapezoidal quadrature against the analytic conical DC bypass.
    x = np.linspace(0, 1, 10001)
    radius = 0.004 - 0.002 * x
    resistance = np.trapezoid(8 * 0.004 * 0.1 / (np.pi * radius**4), x)
    row = [0.1, 0.004, 0.002, 0.0004, 0.0002, 4e5, 4e5, 0, 0, 0.004]
    ac = admittance(exe, [row], [[1e8, 2e9, 5e-10]], 1040.0, 1.0, 1, 4)
    np.testing.assert_allclose(ac[0, 0, 0] * resistance, 1.0, rtol=3e-8)
    print("PASS: tapered DC resistance")


def test_gates():
    dt = 0.001
    v = np.array([0.3, 0.3])
    st = np.array([False, True])
    a, b = np.array([8.0, 18.0]), np.array([7.0, 7.0])
    u = gates(st, v, a, b, dt)
    np.testing.assert_allclose(
        u,
        [1 - 0.7 * np.exp(-0.1 * CGS * dt), 0.3 * np.exp(0.01 * CGS * (7 - ICP) * dt)],
    )
    np.testing.assert_allclose(gates(st, v, a, b, 2 * dt), gates(st, u, a, b, dt))
    print("PASS: distinct valve and Starling driving pressures")


def test_devices():
    # Independent dimensional residual on two devices sharing a network.
    dt = 0.001
    a = np.array(
        [
            [2.0, -0.3, 0.0, 0.0],
            [-0.3, 2.0, -0.4, 0.0],
            [0.0, -0.4, 2.0, -0.3],
            [0.0, 0.0, -0.3, 2.0],
        ]
    )
    group = Devices(
        [(0, 1, False, 0.4, 0.5), (2, 3, True, 0.2, 0.3)], splu(csc_matrix(a)), 4, dt
    )
    p = np.array([9.0, 8.0, 13.0, 8.0])
    for _ in range(50):
        last = group.q.copy()
        new = group.step(p, p)
        np.testing.assert_allclose(
            a @ (new - p), np.repeat(group.q, 2) * [-1, 1, -1, 1], atol=1e-11
        )
        area = np.array([0.4, 0.2]) * (group.g * (1 - 1e-6) + 1e-6)
        dp = np.array([new[0] - new[1], new[2] - ICP - group.g[1] * (new[3] - ICP)])
        inert = 1.04 * np.array([0.5, 0.3]) / area * (group.q - last) / dt
        loss = 1.04 * abs(group.q) * group.q / (2 * area**2)
        np.testing.assert_allclose((inert + loss) / CGS, dp, atol=1e-8)
        p = new
    print("PASS: device mass and momentum residuals")


def test_sites():
    sites = observation_sites(
        [dict(label=f"pw_{i}", L=1.0, M=10) for i in range(1, 117)]
    )
    if len(sites) != 13 or next(x for x in sites if x["name"] == "Brachial") != dict(
        name="Brachial", vessel="pw_21", location_m=0.75
    ):
        raise ValueError("brachial site mapping")
    print("PASS: PWDB 13 sites, left brachial domain 21")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("exe", type=Path)
    exe = parser.parse_args().exe
    test_ac(exe)
    test_dc(exe)
    test_gates()
    test_devices()
    test_sites()
