"""Generate a native EONCardio1D 96-artery input from checked author files."""
import argparse
from dataclasses import dataclass
from pathlib import Path

from fossan_source import (CVP, GAMMA, K1, K2, K3, MU, PD, RHO, T, archive,
                           endpoints, inlet, model, require)
from fossan_steady import ageing, multiplier

# Keep the complete cell fields of short cerebral connections. Other
# midpoint traces interpolate the two adjacent cell centres on even grids.
FULL_CELLS = frozenset((56, 57, 58, 59, 60, 61, 64, 65, 66, 67, 68, 71, 75,
                        77, 78, 79, 80, 94, 96))
DURATION = 24
SAMPLES = 400
STEPS = 8000


@dataclass(frozen=True)
class Case:
    refine: int = 1
    mode: str = "healthy"
    profile: str = "linear_area"
    inlet_mode: str = "combined"
    substeps: int = 1
    reconstruction: str = "mc"


RUNS = {
    f"{scenario}_{4//r if r <= 4 else '05'}": Case(r, scenario)
    for r in (1, 2, 4, 8) for scenario in ("healthy", "coarctation", "ageing")
}
RUNS.update(
    retained=Case(2, "retained"),
    inertial=Case(2, "inertial"),
    split=Case(2, "split"),
    first=Case(2, inlet_mode="first"),
    linear=Case(2, profile="linear"),
    exponential=Case(2, profile="exponential"),
    csl=Case(2, reconstruction="characteristic_csl"),
    half_dt=Case(2, substeps=2),
)


def divide(segment, mode, new_id):
    """Midpoint is an assumption. Bracket the ambiguous 1D length convention."""
    length, rp, rd = (segment[k] for k in ("L", "Rp", "Rd"))
    lesion = .01
    half = .5*(length-(lesion if mode in ("coarctation", "inertial") else 0.))
    require(half > 0. and segment["radiusType"] == "linear_area", "invalid lesion host")

    def radius(x):
        return ((1-x/length)*rp**2+(x/length)*rd**2)**.5

    up = dict(segment, L=half, Rd=radius(half), tn=new_id)
    down = dict(segment, L=half, Rp=radius(length-half), sn=new_id, label="v18d")
    if mode != "split":
        up.update(stenosis=True, stenosis_inertia=mode == "inertial", Ls=lesion,
                  **{"stenosis rate": 1.-.5**2})  # 50% diameter reduction, §2.6.2
    return up, down


def sample_indices(v):
    m = v["M"]
    if v["label"] in {f"v{i}" for i in FULL_CELLS}:
        return list(range(m))
    return sorted({(m-1)//2, m//2})


def configuration(segments, case, cycles=DURATION, steps=STEPS, period=T, samples=SAMPLES):
    import math
    pairs = endpoints(segments)
    stiff = case.mode == "ageing"
    require(case.mode in ("healthy", "coarctation", "ageing", "retained", "inertial", "split")
            and case.refine in (1, 2, 4, 8) and case.substeps in (1, 2)
            and cycles >= 2 and 0 < samples <= steps and steps % samples == 0,
            "invalid case or sampling resolution")
    network = []
    for i, (sn, tn) in sorted(pairs.items()):
        s = segments[i]
        factor = multiplier(i, stiff)
        v = dict(label=f"v{i}", sn=sn, tn=tn, Rp=s.rp, Rd=s.rd, L=s.length,
                 ff1=K1*factor, ff2=K2, ff3=K3*factor,
                 gamma_profile=GAMMA, radiusType=case.profile, Pd=PD, Pinit=PD,
                 reconstruction=case.reconstruction, wellBalancedArtery=True)
        if i == 1:
            v.update(inlet="Q", inlet_sampling="mean", **{"inlet file": "inlet.dat"})
        if s.rcr:
            z, r, c = s.rcr
            v.update(outletType="wk3", R1=z, R2=r, Cc=c, Pout=CVP)
        if i == 18 and case.mode in ("coarctation", "retained", "inertial", "split"):
            require(not s.rcr, "stenosis cannot replace a terminal")
            network.extend(divide(v, case.mode, max(t for _, t in pairs.values())+1))
        else:
            network.append(v)
    for v in network:
        m = max(2, math.ceil(round(v["L"]/.004, 10)))*case.refine
        v["M"] = m
        v["outputIndex"] = [(j+.5)/m for j in sample_indices(v)]
    count = steps*case.refine*case.substeps
    solver = dict(Period=period, cycles=cycles, outputCycles=cycles-2, Ccfl=.8, dt=period/count,
                  OUTPUTNSTEP=count//samples, output_cycle_end=True, output_precision="roundtrip",
                  cycle_diagnostics=True)
    return dict(project_name="fossan", outputDir="results", solver=solver,
                write_results=["Pface", "Qface", "Aface", "P", "Q", "A"],
                blood=dict(rho=RHO, mu=MU, sigma=.5), network=network)


def setup(folder, case, cycles=DURATION):
    import numpy as np
    segments = model(folder)
    with archive(folder) as file:
        waveform = inlet(file, case.inlet_mode)
    if case.mode == "ageing":
        segments, _ = ageing(segments, float(np.trapezoid(waveform[:, 1], waveform[:, 0])/T))
    return configuration(segments, case, cycles), waveform


def write_case(path, cfg, waveform):
    import numpy as np
    import yaml
    with (path/"inlet.dat").open("x") as stream:
        np.savetxt(stream, waveform, fmt="%.17g")
    with (path/"case.yaml").open("x") as stream:
        yaml.safe_dump(cfg, stream, sort_keys=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case", choices=RUNS, default="healthy_4")
    parser.add_argument("--cycles", type=int, default=DURATION)
    args = parser.parse_args()
    data = setup(args.sources, RUNS[args.case], args.cycles)
    args.output.mkdir(parents=True, exist_ok=False)
    write_case(args.output, *data)
