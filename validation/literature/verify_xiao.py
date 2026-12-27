"""Check the complete Xiao result set without raw data or the author manuscript."""
import argparse
import json
from pathlib import Path

from audit_windkessel import near, require
from audit_xiao import REFINEMENTS, REPORT
from verify_windkessel import finite, hashes, indexed, tables
from windkessel_sweep import sha, source_ids, SOURCES
from xiao_figures import SITES, PRINTED
from xiao_figure14 import PANELS, LOCATIONS
from xiao_network import INLET, PAPER_SHA256, BRANCHES, full_model
from xiao_stations import GRIDS, DATA, sources
from xiao_sweep import BEATS, RUNS, TUNING, setup

HERE = Path(__file__).resolve().parent
FACE_CODE = [*SOURCES, "validation/literature/xiao_sweep.py"]
TUNE = {"case.yaml", "tuneWK_validation.log", "tuneWK.log", "tuneWK_loads.csv",
        "xiao20_new.yaml", INLET.name}
TABLES = {"runs", "waves", "axes", "changes", "diastole", "splits", "axes14", "figure14"}


def inventory(info, current):
    manifest = info["manifest"]
    hashes(manifest["sources"], FACE_CODE)
    hashes(info["audits"], ("audit_xiao.py", "xiao_diastole.py", "xiao_figures.py",
                            "xiao_figure14.py", "audit_windkessel.py"))
    require(manifest["paper"] == PAPER_SHA256 and manifest["runs"] == list(RUNS) and
            set(info["raw"]) == set(RUNS), "incomplete full aorta run")
    hashes({k: manifest[k] for k in ("solver", "inlet")}, ("solver", "inlet"))
    interior = info["interior"]
    repeat = interior["manifest"]
    require(repeat["runs"] == list(GRIDS) and set(interior["files"]) == set(GRIDS)
            and all(repeat[k] == manifest[k] for k in ("paper", "solver", "inlet")),
            "interior case set")
    hashes(repeat["sources"], [*FACE_CODE, "validation/literature/xiao_stations.py"])
    require(all(repeat["sources"][k] == v for k, v in manifest["sources"].items()),
            "cell and face implementations differ")
    if current:
        require(sources() == repeat["sources"] and sha(INLET) == manifest["inlet"] and
                all(sha(HERE/k) == v for k, v in info["audits"].items()),
                "current sources or inlet differ from the record")
    data = {"case.yaml", INLET.name, "results/cycle_diagnostics.csv"}
    for v in full_model()["network"]:
        data.update("results/"+v["label"]+"_"+f+"face.dat" for f in "PQA")
    for key, files in info["raw"].items():
        hashes(files, data | ({"tune/"+p for p in TUNE} if key in TUNING else set()))
        require(files[INLET.name] == manifest["inlet"], "unexpected waveform")
        if key in TUNING:
            require(files["tune/"+INLET.name] == manifest["inlet"], "calibration inlet changed")
        if key in GRIDS:
            cells = interior["files"][key]
            hashes(cells, DATA)
            for name in (INLET.name, "results/cycle_diagnostics.csv"):
                require(cells[name] == files[name], "trajectory changed on cell output")


def verify_runs(data, info):
    finite(data["runs"], ("run",))
    runs = indexed(data["runs"], ["run"], [(k,) for k in RUNS])
    require(info["cycles"] == BEATS*len(RUNS) and info["steps"] ==
            sum(int(r["steps"]) for r in data["runs"]), "time inventory")
    for (k,), r in runs.items():
        dx, dt = RUNS[k]
        cfg = setup(k)
        n = round(.955e6/dt)
        stride = cfg["solver"]["OUTPUTNSTEP"]
        samples = BEATS*n//stride-(BEATS-1)*n//stride+int(BEATS*n % stride != 0)
        require((float(r["dx_mm"]), float(r["dt_us"])) == (dx, dt)
                and int(r["steps"]) == BEATS*n and int(r["samples"]) == samples
                and int(r["cells"]) == sum(v["M"] for v in cfg["network"]), "clock or grid "+k)
        near(float(r["inlet_mean_ml_s"]), 102.82919450733, "inflow")
        for tag, limit in (("wall_max_pa", 1.e-7), ("mean_wk3_diff_pa", 1.e-6),
                           ("stored_volume_residual_m3", 1.e-15), ("network_volume_residual_m3", 1.e-13),
                           ("junction_flow_residual_m3_s", 1.e-13)):
            require(0. <= float(r[tag]) < limit, "conservation "+tag)
        near(float(r["RT"])*float(r["CT"]), float(r["tau"]), "time constant")
        near(float(r["conduit"])+float(r["peripheral"]), float(r["CT"]), "compliance")
        if k not in TUNING:
            near(float(r["RT"]), 115822260.889, "table resistance")
        if k == "dense":
            require(float(r["sampling_loss_pa"]) < 1.e-7, "subsampled dense run")
    return runs


def verify_panels(data):
    names = [field+site for field in "PQ" for site in SITES]
    finite(data["axes"], ("panel",))
    axis = indexed(data["axes"], ["panel"], [(k,) for k in names])
    require(sum(int(r["points"]) for r in data["axes"]) == 1145
            and sum(int(r["fragments"]) for r in data["axes"]) == 594, "Figure 13 point count")
    for r in data["axes"]:
        require(max(float(r[k+"_fit_max_pt"]) for k in "xy") < .015 and
                0. <= float(r["t_first_s"]) < float(r["t_last_s"]) < .955, "Figure 13 coordinates")
    finite(data["waves"], ("run", "field", "site", "face", "vessel"))
    waves = indexed(data["waves"], ("run", "field", "site"),
                    [(k, p[0], p[1]) for k in RUNS for p in names])
    for (key, field, site), r in waves.items():
        label, side = SITES[site]
        require((r["vessel"], r["face"]) == (label, "in" if side == 0 else "out") and
                r["dash_points"] == axis[field+site,]["points"] and int(r["red_points"]) == 955,
                "panel identity")
        for f, expected in zip(("avg", "max", "sys", "dias"), PRINTED[names.index(field+site)]):
            near(float(r["printed_"+f+"_pct"]), expected, "original figure metric")
            near(float(r[f+"_pct"])-expected, float(r[f+"_diff_pp"]), "metric difference")
        require(0. <= float(r["avg_pct"]) <= float(r["max_pct"]), "Figure 13 error ordering")
    finite(data["axes14"], ("panel", "ink"))
    axis14 = indexed(data["axes14"], ("panel", "ink"),
                     [(k, ink) for k, (_, _, _, inks) in PANELS.items() for ink in inks])
    require(sum(int(r["points"]) for r in data["axes14"]) == 1213 and
            sum(int(r["empty_paths"]) for r in data["axes14"]) == 3, "Figure 14 point count")
    for r in data["axes14"]:
        require(max(float(r[k+"_error_pt"]) for k in "xy") < .02 and
                -.0002 <= float(r["t0"]) < float(r["tn"]) < .9552, "Figure 14 coordinates")
    expected = []
    for panel, (_, _, _, inks) in PANELS.items():
        for ink in ("curved", *inks):
            if ink == "Eq28":
                places = ("Eq28", "no_derivative")
            elif panel in ("A", "C"):
                places = ("Ao4_out",) if panel == "A" else ("R_iliac_out",)
            else:
                places = LOCATIONS
            expected.extend((k, panel, ink, pos) for k in GRIDS for pos in places)
    finite(data["figure14"], ("run", "panel", "ink", "field", "station"), ("outer_l2_pct",))
    results = indexed(data["figure14"], ("run", "panel", "ink", "station"), expected)
    for (_, panel, ink, _), r in results.items():
        count = "955" if ink == "curved" else axis14[panel, ink]["points"]
        require(r["points"] == count and r["field"] == ("Q" if panel == "Q" else "P") and
                (r["outer_l2_pct"] == "") == (ink == "curved") and
                0. <= float(r["rms"]) <= float(r["max_absolute"]) and
                0. <= float(r["cell_wall_max_pa"]) < 1.e-7, "Figure 14 result")
    return waves, results


def verify_comparisons(data):
    finite(data["changes"], ("comparison", "first", "second", "field", "site"))
    indexed(data["changes"], ("comparison", "first", "second", "field", "site"),
            [(*pair, field, site) for pair in REFINEMENTS for field in "PQ" for site in SITES])
    finite(data["splits"], ("run", "vessel"))
    branches = {v[0]: v[-1] for v in BRANCHES}
    rows = indexed(data["splits"], ("run", "vessel"), [(k, v) for k in RUNS for v in branches])
    for (_, label), r in rows.items():
        near(float(r["published_pct"]), branches[label], "Table V flow")
        near(float(r["computed_pct"])-branches[label], float(r["difference_pp"]), "split difference")
    finite(data["diastole"], ("run", "segment", "phase"))
    indexed(data["diastole"], ("run", "segment", "phase"),
            [(k, s, r) for k in RUNS for s in ("Ao4", "Ao10", "R_iliac")
             for r in ("systole", "diastole", "late")])


def match_wk(info, runs, folder, current):
    """Two separate calibration executions per policy must agree."""
    from verify_windkessel import verify
    wk, data = verify(folder, current)
    require(wk["manifest"]["solver"] == info["manifest"]["solver"], "different executable")
    for key, method in TUNING.items():
        files = wk["input_hashes"]["xiao20/"+method]
        require(all(files[k] == info["raw"][key]["tune/"+k] for k in TUNE),
                "non-identical standalone calibration "+key)
        beat = next(v for v in data["holdout"] if v["network"] == "xiao20"
                    and v["strategy"] == method and int(v["cycle"]) == BEATS)
        pd, ps = (float(runs[key,][f"aorta_{k}_pa"]) for k in ("pd", "ps"))
        near(abs(pd-9500.)/9500., float(beat["error_pd"]), "independent diastolic pressure")
        near(abs(ps-pd-7300.)/7300., float(beat["error_pulse"]), "independent pulse pressure")


def verify(folder=REPORT, current=False, wk=None):
    info = json.loads((folder/"summary.json").read_text())
    inventory(info, current)
    data = tables(folder, info, TABLES)
    runs = verify_runs(data, info)
    verify_panels(data)
    verify_comparisons(data)
    if wk:
        match_wk(info, runs, wk, current)
    return info, data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=REPORT)
    parser.add_argument("--current", action="store_true")
    parser.add_argument("--windkessel", type=Path, help="compare five independent calibrations")
    args = parser.parse_args()
    summary, _ = verify(args.directory, args.current, args.windkessel)
    print(summary["cycles"], "face and", BEATS*len(GRIDS), "cell-centre cycles verified")
