"""Reconstruct the 20-segment full aorta in Xiao et al., doi:10.1002/cnm.2598.

Table values and the pressure target are separate experiments. The radius
power law uses metres in the solver, while the paper uses diameter in mm.
"""
import argparse
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INLET = ROOT/"input"/"uta_compare"/"uta_inlet.dat"
PAPER = "https://bloodflow.engin.umich.edu/wp-content/uploads/sites/165/2014/08/cnm_2598_Rev.pdf"
PAPER_SHA256 = "de84266814b875dc3f323a52b9ab2973d8e0d41c5286776069028f6dce1550e7"

# Xiao et al. (2014), Table IV, rows 1-10. Length (cm), radii (mm),
# wave speeds (m/s) printed to two decimals.
AORTA = [
    (7.0357, 15.2, 13.9, 4.77, 4.91),
    (.8, 13.9, 13.7, 4.91, 4.93),
    (.9, 13.7, 13.5, 4.93, 4.94),
    (6.4737, 13.5, 12.3, 4.94, 5.09),
    (15.2, 12.3, 9.9, 5.09, 5.43),
    (1.8, 9.9, 9.7, 5.43, 5.46),
    (.7, 9.7, 9.62, 5.46, 5.48),
    (.7, 9.62, 9.55, 5.48, 5.49),
    (4.3, 9.55, 9.07, 5.49, 5.57),
    (4.3, 9.07, 8.6, 5.57, 5.66),
]

# Rows 11-20 with parent from Fig. 12. Length (cm), radius (mm), c (m/s),
# R1 (1e7), R2 (1e8), C (1e-10) in SI, last column from Table V (%).
BRANCHES = [
    ("Brachiocephalic", 1, 3.4, 6.35, 6.20, 5.1918, 10.6080, 8.6974, 10.41),
    ("L_carotid", 2, 3.4, 3.6, 7.36, 19.1515, 52.2129, 1.7670, 2.14),
    ("L_subclavian", 3, 3.4, 4.8, 6.75, 9.8820, 13.0183, 7.0871, 8.27),
    ("Celiac", 5, 3.2, 4.45, 6.90, 11.7617, 7.5726, 12.1836, 13.24),
    ("SMA", 6, 6., 3.75, 7.27, 17.4352, 5.5097, 16.7453, 15.97),
    ("R_renal", 7, 3.2, 2.8, 7.93, 34.1378, 5.3949, 17.1017, 13.15),
    ("L_renal", 8, 3.2, 2.8, 7.93, 34.1378, 5.3949, 17.1017, 13.15),
    ("IMA", 9, 5., 2., 8.77, 74.0167, 46.2252, 1.9959, 2.16),
    ("R_iliac", 10, 8.5, 6., 6.31, 5.9149, 10.1737, 9.0686, 10.76),
    ("L_iliac", 10, 8.5, 6., 6.31, 5.9149, 10.1737, 9.0686, 10.76),
]


def full_model(dx=.001, cycles=18, mode="table", inlet="uta_inlet.dat",
               fixed=.00005, stride=10, reconstruction="mc"):
    """Tables IV–V in SI. Use *one* reference speed across all tapers."""
    total = sum(b[-1] for b in BRANCHES)
    if mode not in ("table", "xiao", "broyden"):
        raise ValueError("unsupported calibration mode")

    def vessel(label, source, sink, length, rp, rd):
        # Avoid ceil(3.0000000000000004) on decimal lengths.
        cells = max(2, math.ceil(round(.01*length/dx, 12)))
        return dict(label=label, sn=source, tn=sink, L=round(length*.01, 9), M=cells,
                    Rp=round(rp*.001, 9), Rd=round(rd*.001, 9),
                    reference_wave_speed=dict(speed=13.3, radius=.0005, exponent=.3),
                    reconstruction=reconstruction, wellBalancedArtery=True,
                    Pd=9500., Pinit=0., gamma_profile=9)

    network = [vessel(f"Ao{i}", i, i+1, length, rp, rd)
               for i, (length, rp, rd, _, _) in enumerate(AORTA, 1)]
    network[0].update(inlet="Q", inlet_sampling="mean", **{"inlet file": inlet})
    for j, (name, parent, length, r, _, r1, r2, c, percent) in enumerate(BRANCHES, 12):
        branch = vessel(name, parent+1, j, length, r, r)
        branch.update(outletType="wk3", R1=round(r1*1.e7), R2=round(r2*1.e8),
                      Cc=round(c*1.e-10, 15), Pout=0.)
        if mode != "table":
            branch["flowPercent"] = percent/total
        network.append(branch)
    settings = dict(Period=.955, cycles=cycles, outputCycles=cycles-1, Ccfl=.85, OUTPUTNSTEP=stride,
                    output_cycle_end=True, output_precision="roundtrip", cycle_diagnostics=True)
    if fixed is not None:
        settings["dt"] = fixed
    case = dict(project_name="xiao20", outputDir="results", write_results=["Pface", "Qface", "Aface"],
                blood=dict(rho=1060., mu=.004, sigma=.5), solver=settings, network=network)
    if mode != "table":
        case["tuneWindKessel"] = dict(Pd=9500., Ps=16800., tau=1.79, targetVessel="Ao10",
                                      targetSide="outlet", warmStart="inlet_shift", update=mode,
                                      minCycles=3, maxCycles=60, maxIter=40)
    return case


def main():
    import yaml
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--mode", choices=("table", "xiao", "broyden"), default="table")
    ap.add_argument("--dx", type=float, default=.001, help="maximum cell length in m")
    ap.add_argument("--dt", type=float, default=.00005, help="maximum time step in s")
    ap.add_argument("--cycles", type=int)
    args = ap.parse_args()
    if not math.isfinite(args.dx) or args.dx <= 0 or not math.isfinite(args.dt) or args.dt <= 0:
        ap.error("dx and dt must be positive")
    cycles = args.cycles if args.cycles is not None else (18 if args.mode == "table" else 3)
    if cycles < 1:
        ap.error("cycles must be positive")
    import os
    path = args.output.resolve()
    inlet = os.path.relpath(INLET, path.parent)
    cfg = full_model(args.dx, cycles, args.mode, inlet, args.dt)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as f:
        f.write("# Xiao et al. (2014), Tables IV-V, doi 10.1002/cnm.2598\n"
                "# Run from this directory. See validation/literature/xiao.md.\n")
        yaml.safe_dump(cfg, f, sort_keys=False)


if __name__ == "__main__":
    main()
