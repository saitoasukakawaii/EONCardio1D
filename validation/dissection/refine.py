"""Reproduce the paired pulse refinement check with the C++ CLI. No optional packages."""
from pathlib import Path
import csv
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
template = (Path(__file__).resolve().parents[2] / "input/dissection/paired.yaml").read_text(encoding="utf8")


def check(factor, cfl):
    # Use only odd refinement ratios, preserving the physical positions of both tears.
    if factor % 2 != 1:
        raise ValueError("tear centers require odd refinement ratios")
    case = template.replace("M: 60", f"M: {60*factor}").replace("Ccfl: 0.42", f"Ccfl: {cfl}")
    case = case.replace("OUTPUTNSTEP: 25", "OUTPUTNSTEP: 10000000")
    for j in (5, 54):
        case = case.replace(f"cell: {j},", f"cell: {(2*j+1)*factor//2},")
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        (root / "case.yaml").write_text(case, encoding="utf8")
        result = subprocess.run([exe, "-i", "case.yaml"], cwd=root, capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(result.stderr)
        output = root / "results-dissection"
        with (output / "tears.csv").open(encoding="utf8") as stream:
            peak = 0.
            last = {}
            for row in csv.DictReader(stream):
                where = {"proximal": .022, "distal": .218}[row["id"]]
                if abs(float(row["x_m"])-where) > 1.e-14:
                    raise ValueError("tear moved")
                peak = max(peak, abs(float(row["delta_p_Pa"])))
                last[row["id"]] = row
        with (output / "balance.csv").open(encoding="utf8") as stream:
            worst = 0.
            for row in csv.DictReader(stream):
                worst = max(worst, abs(float(row["TL_defect_m3"])), abs(float(row["FL_defect_m3"])))
        if float(row["time_s"]) != .8 or worst > 2.e-16:
            raise ValueError("unfinished pulse or blood imbalance")
        values = [float(last[tag][direction+"_m3"])*1.e6
                  for tag in ("proximal","distal") for direction in ("forward","reverse")]
        return [factor*60, cfl, int(row["step"]), *values, peak, worst]


writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(["cells","CFL","steps","proximal_forward_mL","proximal_reverse_mL",
                 "distal_forward_mL","distal_reverse_mL","max_abs_tear_dp_Pa","max_defect_m3"])
for f, cfl in ((1,.42),(1,.21),(1,.105),(3,.42),(9,.42)):
    writer.writerow(check(f,cfl))
    sys.stdout.flush()
