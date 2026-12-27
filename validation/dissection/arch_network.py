"""Make synthetic paired-arch variants of repository inputs. Requires PyYAML.

Usage: python3 arch_network.py adan56 /tmp/new-arch
       cd /tmp/new-arch && /path/to/HREATS-TFBLAB -i case.yaml
"""
import argparse
import math
from pathlib import Path
import shutil

import yaml

ROOT = Path(__file__).resolve().parents[2] / "input"
CASES = {
    "jcjWK9": ("jcjWK9/jcjWK9_new", "AorticArchA", "AorticArchB", "LeftCommonCarotid"),
    "adan56": ("adan56/adan56", "aortic_arch_II", "aortic_arch_III", "common_carotid_L"),
    "matthys2007": ("matthys2007/Matthys2007", "AorticArchI", "AorticArchIi", "LeftCarotid"),
}


def generate(name, destination, from_true=False):
    source, upstream, downstream, branch = CASES[name]
    path = ROOT / (source + ".yaml")
    config = yaml.safe_load(path.read_text(encoding="utf-8"))
    network = config["network"]
    vessels = {v["label"]: v for v in network}
    target = vessels[branch]
    midpoint = vessels[upstream]["tn"]
    if target["sn"] != midpoint or vessels[downstream]["sn"] != midpoint:
        raise ValueError("arch labels no longer meet at the expected node")
    config.update(project_name=name + "-paired", outputDir="run", dissection={"pairs": []})
    config["solver"] = dict(scheme="dissection", order=2, cycles=1, Ccfl=.45,
                            Period=config["solver"].get("Period", 1.), OUTPUTNSTEP=1000)
    # Keep published waveform, all ordinary vessel grids, R1/R2/Cc and any
    # given downstream pressure. A missing Pout starts at external pressure.
    for vessel in network:
        if vessel.get("outletType") == "wk3":
            vessel.setdefault("Pout", vessel["Pext"])
    offset = max(v[k] for v in network for k in ("sn", "tn")) + 1
    if not from_true:
        target["sn"] += offset
    for i, label in enumerate([upstream, downstream]):
        tl = vessels[label]
        fl = dict(tl, label=label + "_FL", sn=tl["sn"] + offset, tn=tl["tn"] + offset)
        fl["inlet" if i == 0 else "outlet"] = "wall"
        for key in ("Rp", "Rd"):
            tl[key] *= math.sqrt(.65)
            fl[key] *= math.sqrt(.35)
        network.append(fl)
        n = tl["M"] if "M" in tl else round(tl["L"] / tl["dx"])
        tear = dict(id="entry" if i == 0 else "exit", cell=2 if i == 0 else n - 3,
                    R=1.e7, area=3.e-5, Cd=.8)
        config["dissection"]["pairs"].append(
            dict(trueLumen=label, falseLumen=fl["label"], kappa=[.6, .6], tears=[tear]))
    destination.mkdir(parents=True, exist_ok=False)
    for vessel in network:
        if "inlet file" in vessel:
            waveform = path.parent / vessel["inlet file"]
            shutil.copyfile(waveform, destination / waveform.name)
            vessel["inlet file"] = waveform.name
    (destination / "case.yaml").write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
    print(f"{name}  {len(network)} vessels  {branch} from node {target['sn']}  {destination}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", choices=CASES)
    parser.add_argument("destination", type=Path, help="new directory")
    parser.add_argument("--from-true", action="store_true", help="leave the left carotid attached to the TL")
    args = parser.parse_args()
    generate(args.source, args.destination, args.from_true)
