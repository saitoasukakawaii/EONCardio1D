"""Diagnostic inflow controls for the apparent volume/mean-pressure mismatch.

All use the same support-duration convention as slow_support/fast_support.
Only the explicit 'amplitude' tests omit volume renormalization after the
time dilation. They must never be labelled as the reported stroke volumes.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from fossan_conditions import RATES, modify, settings, waveform
from fossan_network import Case, configuration
from fossan_source import IDENTITIES, T, archive, inlet, model, require, sha
from fossan_study import HERE, execute, validate
from fossan_variants import variant_code

PULSES = ("slow_amplitude", "fast_amplitude", "fast_prior", "fast_amplitude_prior",
          "fast_amplitude_literal")


def pulse_code():
    return {**variant_code(), "fossan_pulse.py": sha(HERE/"fossan_pulse.py")}


def pulse(original, key):
    require(key in PULSES, "unknown pulse control")
    mode = key.split("_")[0]
    bpm, et, sv = RATES[mode]
    volume = "amplitude" not in key
    t, q = np.asarray(original).T
    end = np.flatnonzero(abs(q) > 1e-12)[-1]+1
    support = t[end]
    if volume:
        flow = waveform(original, mode, True)
    else:
        # Scale the original ordinate by SV_target/SV_base, and stretch
        # the abscissa independently. Nothing is fitted to a pressure trace.
        scale = sv*1e-6/np.trapezoid(q, t)
        flow = np.column_stack((np.r_[t[:end+1]*(et/support), 60./bpm],
                                np.r_[q[:end]*scale, 0., 0.]))
    actual = np.trapezoid(flow[:, 1], flow[:, 0])*1e6
    expected = sv if volume else sv*et/support
    require(abs(actual-expected) < 1e-6 and np.all(np.diff(flow[:, 0]) > 0), "invalid pulse area")
    return flow, dict(period_s=60./bpm, stroke_ml=float(actual), prescribed_ml=sv,
                      preserve_volume=volume, support_s=float(support), ejection_s=et)


def setup_pulse(folder, key):
    with archive(folder) as file:
        original = inlet(file)
    base = model(folder)
    flow, info = pulse(original, key)
    mode = key.split("_")[0]
    # Keep time, space, material and waveform output grids identical to the
    # two support-duration controls even when all three scaling choices vary.
    reference = settings(base, original, mode+"_support")[0]["solver"]
    duration = info["period_s"]
    if mode == "fast":
        prior = key.endswith(("prior", "literal"))
        q = info["stroke_ml"]*1e-6/duration
        base_q = float(np.trapezoid(original[:, 1], original[:, 0])/T)
        base, notes = modify(base, base_q, q, 90., dynamic=not prior, stiff_first=not prior,
                             literal=key.endswith("literal"))
        info.update(notes)
    cfg = configuration(base, Case(2, "healthy" if mode == "slow" else "ageing"),
                        reference["cycles"], round(duration/reference["dt"])//2, duration)
    require(cfg["solver"] == reference, "changed time grid")
    return cfg, flow, info


def run(solver, sources, directory, resume=False):
    binary = solver.resolve(strict=True)
    manifest = dict(binary=sha(binary), author=IDENTITIES, code=pulse_code(), threads=1, cases=list(PULSES))
    header = directory/"manifest.json"
    if resume:
        require(json.loads(header.read_text()) == manifest, "pulse inputs changed")
    else:
        directory.mkdir(parents=True, exist_ok=False)
        header.write_text(json.dumps(manifest, indent=2, sort_keys=True)+"\n")
    for key in PULSES:
        cfg, flow, _ = setup_pulse(sources, key)
        if resume and (directory/key).exists():
            record = validate(directory/key, cfg, flow)
        else:
            require(sha(binary) == manifest["binary"], "changed solver")
            record = execute(binary, directory/key, cfg, flow)
        print(key, record["results/cycle_diagnostics.csv"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("sources", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    run(args.solver, args.sources, args.directory.resolve(), args.resume)
