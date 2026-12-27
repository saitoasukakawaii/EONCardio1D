"""Run the two actual 1D executables in isolated directories. Stdlib only."""
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

MAIN, MICRO = (Path(arg).resolve() for arg in sys.argv[1:3])
ROOT = Path(__file__).resolve().parents[1]


def launch(folder, *args, error=None):
    result = subprocess.run(args, cwd=folder, capture_output=True, timeout=120,
                            env=dict(os.environ, OMP_NUM_THREADS="2"))
    text = (result.stdout + result.stderr).decode(errors="replace")
    if error:
        assert result.returncode and error in text, text
    else:
        assert result.returncode == 0, text
    return text


def rows(path):
    with path.open(encoding="utf-8") as stream:
        result = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    assert result and all(math.isfinite(x) for row in result for x in row.values())
    return result


def check_beats(path, refresh, cycles):
    all_rows = rows(path)
    assert len(all_rows) == cycles * len(refresh)
    for node, interval in refresh.items():
        log = [r for r in all_rows if r["node"] == node]
        assert [r["cycle"] for r in log] == list(range(1, cycles + 1))
        assert [r["cycle"] for r in log if r["updated"]] == list(range(interval, cycles + 1, interval))
        for i, row in enumerate(log):
            assert row["update_cycles"] == interval and row["updates"] == (i+1)//interval
            assert row["resistance_Pa_s_m3"] > 0
            if i and not row["updated"]:
                assert row["resistance_Pa_s_m3"] == log[i-1]["resistance_Pa_s_m3"]
            if i and row["updated"]:
                assert row["resistance_Pa_s_m3"] != log[i-1]["resistance_Pa_s_m3"]


def micro():
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name in ("regulatedWK", "regulatedTree"):
            path = ROOT / "examples" / (name + ".yaml")
            launch(work, MICRO, path, "on.csv")
            check_beats(work/"on.regulation.csv", {2: 3}, 10)
            launch(work, MICRO, path, "off.csv", "--regulation", "off")
            assert not (work/"off.regulation.csv").exists()
            on, off = rows(work/"on.csv"), rows(work/"off.csv")
            assert len(on) == len(off) == 10000
            assert max(abs(row["residual1D_m3"]) for row in on) < 1.e-14
            # Regulated tree can use a shorter validated convolution tail.
            assert max(abs(x["P2_Pa"] - y["P2_Pa"]) for x, y in zip(on[:3000], off[:3000])) < 1.e-5
            assert max(abs(x["P2_Pa"] - y["P2_Pa"]) for x, y in zip(on[3000:], off[3000:])) > 1.
            if name == "regulatedWK":
                # Downsampling the ordinary trace must not change feedback or drop the final row.
                sparse = path.read_text(encoding="utf-8").replace("  steps: 10000", "  steps: 10000\n  outputEvery: 77")
                (work/"sparse.yaml").write_text(sparse, encoding="utf-8")
                launch(work, MICRO, "sparse.yaml", "sparse.csv", "--benchmark")
                assert rows(work/"sparse.csv") == on[76::77] + [on[-1]]
                assert (work/"sparse.regulation.csv").read_bytes() == (work/"on.regulation.csv").read_bytes()
                (work/"invalid.yaml").write_text(sparse.replace("outputEvery: 77", "outputEvery: 0"), encoding="utf-8")
                launch(work, MICRO, "invalid.yaml", "error.csv", error="outputEvery")
        plain = ROOT/"examples/multiWK.yaml"
        launch(work, MICRO, plain, "default.csv")
        launch(work, MICRO, plain, "disabled.csv", "--regulation", "off")
        assert (work/"default.csv").read_bytes() == (work/"disabled.csv").read_bytes()
        assert "no subsequent step" in launch(work, MICRO, plain, "short.csv", "--regulation", "on")
        assert (work/"short.csv").read_bytes() == (work/"default.csv").read_bytes()
        launch(work, MICRO, plain, "no.csv", "--regulation", "maybe", error="on or off")
        for name, nodes in (("regulatedOrders", [2, 4, 6, 8, 10]), ("regulatedPaired", [2, 6])):
            launch(work, MICRO, ROOT/"examples"/(name + ".yaml"), "models.csv")
            check_beats(work/"models.regulation.csv", dict.fromkeys(nodes, 3), 10)
            data = rows(work/"models.csv")
            assert len(data) == 1000 and max(abs(row["residual1D_m3"]) for row in data) < 1.e-14
            if name == "regulatedOrders":
                first = rows(work/"models.regulation.csv")[:len(nodes)]
                assert all(row["initial_resistance_Pa_s_m3"] == 1.4e9 for row in first)


def ordinary():
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        shutil.copyfile(ROOT/"input/regulation/inlet.txt", work/"inlet.txt")
        launch(work, MAIN, "-i", ROOT/"input/regulation/mixed.yaml")
        check_beats(work/"results/regulation.csv", {3: 3, 4: 4}, 10)
        # A singleTree with no explicit time grid still requires a fixed
        # convolution lattice. Compare a short run to an explicit 10 us grid.
        mixed = (ROOT/"input/regulation/mixed.yaml").read_text(encoding="utf-8")
        small = mixed.replace("Period: 0.8", "Period: 0.001").replace("cycles: 10, nsteps: 1000", "cycles: 2")
        small = small.replace("inlet file: inlet.txt", "inlet file: short.txt")
        (work/"short.txt").write_text("0 2.2e-6\n0.0005 3.e-6\n0.001 2.2e-6\n", encoding="ascii")
        for name, case in (("implicit", small), ("explicit", small.replace("cycles: 2", "cycles: 2, nsteps: 100"))):
            (work/"short.yaml").write_text(case + "\noutputDir: " + name + "\n", encoding="utf-8")
            launch(work, MAIN, "-i", "short.yaml")
        for item in ("tree_P.dat", "wk_Q.dat", "regulation.csv"):
            assert (work/"implicit"/item).read_bytes() == (work/"explicit"/item).read_bytes(), item
        invalid = small.replace("outletType: micro", "outletType: micro_bad", 1)
        (work/"invalid.yaml").write_text(invalid, encoding="utf-8")
        launch(work, MAIN, "-i", "invalid.yaml", error="unknown or missing outletType")
        # An adaptive CFL run with the original WK3 and pure-R boundaries.
        source = """blood: {rho: 1055, mu: 0.0049}
solver: {Period: 0.8, cycles: 5, Ccfl: 0.55, outputCycles: 0, OUTPUTNSTEP: 20}
network:
  - {label: vessel, sn: 1, tn: 2, L: 0.15, M: 10, R0: 0.003, E: 500000, h0: 0.0003, Pd: 10000, inlet: Q, inlet file: inlet.txt, LOAD}
"""
        for load in ("outletType: wk3, R1: 1.4e8, R2: 3.2e9, Cc: 2.e-10",
                     "outletType: resistance, R_TOT: 3.4e9",
                     "outletType: micro, load: {type: RC, Pa0: 10000, Pout: 0, Rd: 3.4e9, C: 2.e-10}"):
            text = source.replace("LOAD", load)
            file = work/"case.yaml"
            file.write_text(text + "outputDir: plain\n", encoding="utf-8")
            launch(work, MAIN, "-i", file)
            opt = "regulation: {enabled: true, updateCycles: 2, tau: 9., referenceFlow: 1.e-6}\n"
            file.write_text(text + opt + "outputDir: off\n", encoding="utf-8")
            launch(work, MAIN, "-i", file, "--regulation", "off")
            assert not (work/"off/regulation.csv").exists()
            p = Path("vessel_P.dat")
            assert (work/"off"/p).read_bytes() == (work/"plain"/p).read_bytes()
            file.write_text(text + opt + "outputDir: on\n", encoding="utf-8")
            launch(work, MAIN, "-i", file)
            check_beats(work/"on/regulation.csv", {2: 2}, 5)
            assert (work/"on"/p).read_bytes() != (work/"plain"/p).read_bytes()
        file.write_text(text + "regulation: {enabled: true, tau: -1}\noutputDir: bad\n", encoding="utf-8")
        launch(work, MAIN, "-i", file, error="regulation")
        assert not (work/"bad/regulation.csv").exists()


def port_equivalence():
    # A micro R and a conventional resistance must see the same end state.
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        shutil.copyfile(ROOT/"input/regulation/inlet.txt", work/"inlet.txt")
        for model, profile, wall in (
            ("profile", "momentum_profile: womersley, wall_friction: womersley,", ""),
            ("wall", "", "viscoelastic_model: kelvin_voigt, phi_visco: 3000, viscoelastic_boundary: interior_gradient,"),
        ):
            for kind, load in (
                ("native", "outletType: resistance, R_TOT: 3.4e9"),
                ("micro", "outletType: micro, load: {type: R, R: 3.4e9, Pa0: 10000, Pout: 0}"),
            ):
                source = f"""blood: {{rho: 1055, mu: 0.0049}}
solver: {{{profile} Period: 0.8, cycles: 1, Ccfl: 0.5, OUTPUTNSTEP: 4}}
write_results: [Pface, Qface]
outputDir: {model}-{kind}
network:
  - {{label: tube, sn: 1, tn: 2, L: 0.15, M: 10, R0: 0.003, E: 500000, h0: 0.0003, Pd: 10000, {wall} inlet: Q, inlet file: inlet.txt, {load}}}
"""
                (work/"port.yaml").write_text(source, encoding="utf-8")
                launch(work, MAIN, "-i", "port.yaml")
            for field in ("tube_Pface.dat", "tube_Qface.dat"):
                native = (work/f"{model}-native"/field).read_bytes()
                assert native and native == (work/f"{model}-micro"/field).read_bytes(), (model, field)


def legacy_tree():
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        src = ROOT/"input/cca_ST"
        shutil.copyfile(src/"cca_inlet.dat", work/"cca_inlet.dat")
        text = (src/"cca.yaml").read_text(encoding="utf-8")
        text = text.replace("outletType: st", "outletType: st\n    tree_convolution: partitioned")
        text += "\nregulation: {enabled: true, tau: 20, updateCycles: 2, referenceFlow: 4.e-6}\n"
        (work/"case.yaml").write_text(text + "outputDir: on\n", encoding="utf-8")
        launch(work, MAIN, "-i", "case.yaml")
        check_beats(work/"on/regulation.csv", {2: 2}, 4)
        (work/"case.yaml").write_text(text + "outputDir: off\n", encoding="utf-8")
        launch(work, MAIN, "-i", "case.yaml", "--regulation", "off")
        on, off = [next((work/d).glob("*_pL.dat")).read_text().splitlines() for d in ("on", "off")]
        assert len(on) == len(off) == 4*16384
        assert on[:2*16384] == off[:2*16384] and on[2*16384:] != off[2*16384:]
        assert all(math.isfinite(float(line.split()[1])) for line in on)
        # The gain must also scale the cached tail on the first step of the new beat.
        direct = text.replace("tree_convolution: partitioned", "tree_convolution: direct")
        assert direct != text
        (work/"case.yaml").write_text(direct + "outputDir: direct\n", encoding="utf-8")
        launch(work, MAIN, "-i", "case.yaml")
        exact = next((work/"direct").glob("*_pL.dat")).read_text().splitlines()
        assert len(exact) == len(on)
        worst = max(abs(float(a.split()[1]) - float(b.split()[1])) for a, b in zip(on, exact))
        print(f"regulated tree maximum pressure difference (partitioned vs direct): {worst:.3g}")
        assert worst < 1.e-6, worst


def shock():
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        src = (ROOT/"input/shock/sdirk.yaml").read_text(encoding="utf-8")
        for name in ("wk3_sdirk2", "wk3_implicit", "wk3"):
            text = src.replace("cycles: 1", "cycles: 3").replace("wk3_sdirk2", name)
            if name == "wk3":
                text = text.replace("Cc: 1.0e-13", "Cc: 1.0e-10")
            (work/"case.yaml").write_text(text + "\nregulation: {enabled: true, updateCycles: 2, tau: 1, referenceFlow: 1.e-5}\n",
                                          encoding="utf-8")
            launch(work, MAIN, "-i", "case.yaml")
            check_beats(work/"results-sdirk/regulation.csv", {2: 2}, 3)
            report, = rows(work/"results-sdirk/shock_summary.csv")
            assert report["max_WK_error"] < 1.e-14 and report["max_mass_error"] < 1.e-14


if __name__ == "__main__":
    micro()
    ordinary()
    port_equivalence()
    shock()
    if "--legacy-sst" in sys.argv[3:]:
        legacy_tree()
    print("peripheral regulation CLI checks passed")
