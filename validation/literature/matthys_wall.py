#!/usr/bin/env python3
"""Measured silicone viscosity on the B5 geometry. Separate from the elastic gates."""
import argparse
import json
from pathlib import Path
import sys
import tempfile

import numpy as np
import yaml

from audit_boileau import channels, read_ref, read_waveforms
from audit_boileau_refinement import refinement
from boileau_suite import run, source_hashes
from prepare_boileau import Archive, MATTHYS, prepare, sha, table_metrics


TAGS = ("004", "002", "001")
VISCOSITIES = (2700, 3000, 3300)


def setup(archive, directory, tag, phi, ends="zero_gradient"):
    """Change only the wall and its boundary traction, keeping the original loads."""
    if ends not in ("zero_gradient", "interior_gradient"):
        raise ValueError("unknown boundary traction")
    meta = prepare(archive, 5, directory, float("0." + tag))
    if phi is None:
        return meta
    if not np.isfinite(phi) or phi <= 0.:
        raise ValueError("expected a positive wall viscosity in Pa s")
    cfg = yaml.safe_load((directory/"network.yaml").read_text())
    spec = yaml.safe_load((directory/"case.yaml").read_text())
    spec["viscoelastic_pressure"] = True
    if ends == "zero_gradient":
        cfg["solver"]["couplingElasticViscoPorts"] = True
    for vessel in cfg["network"]:
        vessel.update(viscoelastic_model="kelvin_voigt", phi_visco=float(phi))
        if ends == "interior_gradient":
            vessel["viscoelastic_boundary"] = ends
    for name, obj in [("network.yaml", cfg), ("case.yaml", spec)]:
        f = directory / name
        f.write_text(yaml.safe_dump(obj, sort_keys=False))
        meta["generated_inputs"][name] = sha(f.read_bytes())
    meta["note"] = "B5 sensitivity study, measured silicone viscosity. Compare to in vitro traces only."
    meta["phi_pa_s"] = phi
    (directory/"mapping.json").write_text(json.dumps(meta, indent=2)+"\n")
    return meta


def compute(archive, root, build, phi, tags, ends="zero_gradient"):
    if phi not in VISCOSITIES or not tags or not set(tags) <= set(TAGS):
        raise ValueError("use the measured mean viscosity or mean ± one standard deviation")
    source_hashes(archive)
    root.mkdir(parents=True, exist_ok=True)
    for tag in tags:
        inputs = root / f"input-{tag}"
        setup(archive, inputs, tag, phi, ends)
        run([build/"literature-published-network", inputs/"case.yaml", root/f"native-{tag}"],
            root/f"native-{tag}.log")
        print(f"Completed viscosity {phi} Pa s, target {tag[-1]} mm", file=sys.stderr)


def errors(ref, sim, kind):
    """Boileau §3.8 RMS and Alastruey Eq. (10) mean absolute waveform error."""
    rms = table_metrics(ref, sim, kind)["rms_pct"]
    scale = ref if kind == "P" else np.max(ref)
    # Eq. (11), Table 3 bands intentionally overlap at index 5. Use the
    # recorded window of each trace, including any small overlap or gap
    # relative to 827 ms. No data are appended to make an exact cycle.
    if len(ref)<41 or ref.shape!=sim.shape:
        raise ValueError("expected matched signals with at least 20 positive frequencies")
    amplitudes = np.abs(np.fft.rfft(np.stack((ref,sim)), axis=1))[:,1:21]
    if amplitudes[0,0] <= 1.e-12*np.max(np.abs(ref)):
        raise ValueError("undefined fundamental amplitude")
    differences = 100.*np.abs(amplitudes[0]-amplitudes[1])/amplitudes[0,0]
    return {"rms_pct": rms, "mae_pct": float(100.*np.mean(np.abs((sim-ref)/scale))),
            "spectrum_1_5_pct": float(np.mean(differences[:5])),
            "spectrum_5_20_pct": float(np.mean(differences[4:]))}


def compare(archive, root, tag, phi, ends="zero_gradient"):
    """Regenerate the entire input from the pinned author data for every audit."""
    out = root / f"native-{tag}"
    with tempfile.TemporaryDirectory() as tmp:
        inputs = Path(tmp) / "b5"
        setup(archive, inputs, tag, phi, ends)
        meta, spec, _, data, mass, storage, periodic = read_waveforms(inputs, out)
        count = spec["samples_per_cycle"]+1
        last = data[-count:]
        sites = {name: {} for name, _ in MATTHYS}
        for item in meta["references"]:
            if not item["method"].startswith("Exp_"):
                continue
            site = item["site"]
            trace = read_ref(inputs, item)
            kind, ref = channels(item["method"], trace)[0]
            if (np.min(trace[:,0]) < 0. or np.max(trace[:,0]) > meta["period"]):
                raise ValueError("experimental phase outside cycle")
            if not np.allclose(np.diff(trace[:,0]) % meta["period"], .001, rtol=0., atol=1.1e-6):
                raise ValueError("expected consecutive 1 kHz experimental samples")
            wave = last[f"{site}_{kind}"]
            sim = np.interp(trace[:,0], last["phase_s"], wave)
            sites[site][kind] = dict(errors(ref, sim, kind), samples=len(trace))
    if any(set(m) != {"P", "Q"} for m in sites.values()):
        raise ValueError("missing experimental pressure or flow")
    avg = {k: {m: float(np.mean([s[k][m] for s in sites.values()]))
               for m in ("rms_pct", "mae_pct", "spectrum_1_5_pct", "spectrum_5_20_pct")}
           for k in ("P", "Q")}
    return {"phi_pa_s": phi, "dx_target_m": meta["dx_target_m"],
            "inputs": meta["generated_inputs"], "raw_sha256": sha((out/"waveforms.csv").read_bytes()),
            "mass_m3": mass, "periodicity_worst_relative_l2": max(periodic),
            "numerical_checks": mass < 1.e-12 and storage < 1.e-17 and max(periodic) < 1.e-3,
            "site_average": avg, "sites": sites}


def study(archive, elastic, directory, build=None, ends="zero_gradient"):
    archive = Archive(archive)
    results = {"geometry_and_data": "10.6084/m9.figshare.1586944.v1 / B5",
               "numerical_text_sha256": source_hashes(archive)["B5"],
               "wall_law": "https://pmc.ncbi.nlm.nih.gov/articles/PMC3278302/ Eq. (5)",
               "scope": "8 sites, no fitted phase or parameters. Checks on numerics only.",
               "spectrum": "DFT bins of each recorded 1 kHz window. Index 5 in both bands.",
               "models": {}}
    if ends == "interior_gradient":
        results["viscoelastic_boundary"] = ends
    for phi in (None, *VISCOSITIES):
        label = "elastic" if phi is None else f"phi-{phi}"
        root = elastic if phi is None else directory / label
        if build and phi is not None:
            compute(archive, root, build, phi, TAGS, ends)
        runs = [compare(archive, root, tag, phi, ends) for tag in TAGS]
        grids = refinement(root,5)
        results["models"][label] = {"runs": runs,
                                   "worst_fine_grid_change": grids["worst_fine"],
                                   "numerical_checks": grids["pass"] and
                                   all(r["numerical_checks"] for r in runs)}
        print(label, runs[-1]["site_average"], file=sys.stderr)
    results["numerical_checks"] = all(x["numerical_checks"] for x in results["models"].values())
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path, help="derived.zip from assemble_boileau.py")
    p.add_argument("elastic", type=Path, help="b5 directory of an existing elastic Boileau run")
    p.add_argument("directory", type=Path, help="wall sensitivity evidence directory")
    p.add_argument("--build", type=Path, help="run nine new cases, otherwise re-audit only")
    p.add_argument("--ends", choices=("zero_gradient", "interior_gradient"), default="zero_gradient")
    args = p.parse_args()
    result = study(args.archive, args.elastic, args.directory, args.build, args.ends)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if result["numerical_checks"] else 1)
