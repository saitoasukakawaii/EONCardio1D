"""Sensitivity estimate for an isolated, circular, short orifice (SI)."""
import math


def inertance(density, area, length):
    """Return rho/K in Pa s^2/m^3. Rayleigh end correction per side.

    Brandão and Schnitzer, https://arxiv.org/abs/2001.04904, eqs. (1.2)-(1.5).
    Rigid plate, inviscid fluid, small amplitude, zero bias flow. Applying this
    estimate to a deforming lumen with net flow is a modeling assumption.
    """
    if not (density > 0. and area > 0. and length >= 0.
            and all(map(math.isfinite, (density, area, length)))):
        raise ValueError("expected positive density, area and nonnegative length")
    radius = math.sqrt(area/math.pi)
    return density*(length+2.*.8217*radius)/area
