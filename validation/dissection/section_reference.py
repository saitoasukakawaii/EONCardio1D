"""Independent oscillatory pipe and duct responses, no finite elements."""
import math

import numpy as np
from scipy.special import ive


def rectangle(ratio):
    return np.array([[0., 0.], [ratio, 0.], [ratio, 1.], [0., 1.]])


def duct(z, ratio):
    """Odd sine series in y, exact no-slip at both ends of each x interval.

    Unit forcing, width a, height b, ab = pi. Compare with the oscillatory
    rectangular-duct solution in Morris & Forster, ASME 2000.
    """
    a = math.sqrt(math.pi*ratio)
    b = math.pi/a
    q = (np.arange(16384)*2+1)*math.pi
    beta = np.sqrt(z+(q/b)**2)
    v = beta*(a/2.)
    admittance = (8./q**2*(1.-np.tanh(v)/v)/beta**2).sum()
    return .5*(1./admittance-z), (a+b)/math.pi


def disk(count=1024):
    t = np.arange(count)*(2.*math.pi/count)
    return np.stack([np.cos(t), np.sin(t)], axis=1)


def pipe(z):
    root = np.sqrt(z)
    return root*ive(1, root)/ive(2, root)


def report():
    from section_kernel import discretize, gain, reduce_kernel
    alpha = np.geomspace(.1, 250., 201)
    z = 1j*alpha**2
    for ratio in (None, 1., 4.):
        p = disk() if ratio is None else rectangle(ratio)
        ref = pipe(z) if ratio is None else np.array([duct(s, ratio)[0] for s in z])
        for n in (8, 16, 24):
            model = discretize(p, n)
            k = reduce_kernel(model)
            response = gain(k, z)/ref
            delta = abs(response-1.)
            print("rectangle" if ratio else "disk", ratio, n, len(model.load), len(k["modes"]),
                  "max below 80", max(delta[alpha <= 80.]), "max all", max(delta),
                  "phase deg", max(abs(np.angle(response, deg=True))), flush=True)
            if n == 24 and (max(delta[alpha <= 80.]) > .0002 or max(delta) > .001):
                raise AssertionError("duct frequency response")


if __name__ == "__main__":
    report()
