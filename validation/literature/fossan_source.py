"""Pinned 96-artery sources for Fossan et al., doi:10.1098/rsif.2018.0546.

Read data only. Never import or run external solver code. The regression
fixture has its own identity, separate from the published illustrations.
"""
import argparse
from dataclasses import dataclass
import hashlib
import math
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET

COMMIT = "266211a163eef152f44a900a01498886b0855b04"
RAW = f"https://raw.githubusercontent.com/Fredf10/starfish_networkReduction_tmp/{COMMIT}/UnitTesting/Full96Model/"
XML, HDF = "Full96Model.xml", "Full96Model_sol.hdf5"
PAPER, TABLES = "fossan.pdf", "rsif20180546_si_001.pdf"
SOURCES = {
    XML: (RAW+XML, 117556, "060f4c46378304f987d1d6f91a3c63afbdf9edeacccf39c19f661a6154e0b8c2"),
    HDF: (RAW+HDF, 88832488, "793dc9ee3939af1e040aad5c4ea2c2562f8a3ced96c8a5464bd87653498b5aaa"),
    PAPER: ("https://pmc-oa-opendata.s3.amazonaws.com/PMC6303799.1/PMC6303799.1.pdf",
            1517662, "3bf538a8af60e6aa0ee10a2ed30149f42c647a49710767851b65937efc134c1e"),
    TABLES: ("https://ndownloader.figshare.com/files/13746755",
             108992, "82a51ce4777f54cded664da68d2d527887039de54f546dad23a75f2143c7d5b0"),
}
IDENTITIES = {name: row[2] for name, row in SOURCES.items()}
IDS = tuple(range(1, 97))
RHO, MU, GAMMA = 1060., .0035, 9.
PD, CVP, T = 10665.78944, 666.6, .8
K1, K2, K3 = 300000., -900., 33700.
MMHG = 133.322368


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(path, name):
    _, length, digest = SOURCES[name]
    require(path.is_file() and path.stat().st_size == length and sha(path) == digest,
            f"wrong or missing Fossan source {path}")
    return path


def fetch(folder):
    """Explicit download only. Verify before publishing. Never replace inputs."""
    from urllib.request import urlopen
    folder.mkdir(parents=True, exist_ok=True)
    for name, (url, length, _) in SOURCES.items():
        path = folder/name
        if path.exists():
            check(path, name)
            continue
        with tempfile.NamedTemporaryFile(dir=folder) as f:
            with urlopen(url, timeout=120) as source:
                require(source.geturl().startswith("https://"), "insecure source redirect")
                n = 0
                while block := source.read(1024*1024):
                    n += len(block)
                    require(n <= length, f"oversized Fossan source {name}")
                    f.write(block)
            f.flush()
            path.hardlink_to(check(Path(f.name), name))


@dataclass(frozen=True)
class Segment:
    name: str
    length: float
    rp: float
    rd: float
    children: tuple
    rcr: tuple = ()


def endpoints(segments):
    """Assign one distal node per daughter set, including two-parent joins."""
    parents = {i: [] for i in segments}
    for i, vessel in segments.items():
        children = vessel.children
        require(len(children) <= 2 and len(set(children)) == len(children), f"daughters {i}")
        for d in children:
            require(d in parents and i != d, f"invalid edge {i} to {d}")
            parents[d].append(i)
    require([i for i, pp in parents.items() if not pp] == [1], "expected one root at vessel 1")
    order = [1]
    degrees = {i: len(pp) for i, pp in parents.items()}
    for i in order:
        for d in segments[i].children:
            degrees[d] -= 1
            if not degrees[d]:
                order.append(d)
    require(len(order) == len(segments), "unreachable vessel or cycle")
    for i, pp in parents.items():
        if len(pp) > 1:
            require(len(pp) == 2 and all(segments[j].children == (i,) for j in pp),
                    f"ambiguous merge at {i}")
    nodes = {}
    distal = {}
    for i in sorted(segments):
        key = segments[i].children or (-i,)
        distal[i] = nodes.setdefault(key, len(nodes)+2)
    return {i: (distal[pp[0]] if pp else 1, distal[i]) for i, pp in parents.items()}


def model(folder):
    doc = ET.parse(check(folder/XML, XML)).getroot()
    require(doc.findtext("solverCalibration/solvingSchemeField") == "MacCormack_Flux"
            and doc.findtext("simulationContext/gravitationalField") == "False"
            and float(doc.findtext("simulationContext/centralVenousPressure")) == CVP
            and tuple(float(doc.findtext("globalFluid/"+key)) for key in ("rho", "my", "gamma"))
            == (RHO, MU, GAMMA), "mismatched model constants")
    bc = {int(b.get("vesselId")): b[0] for b in doc.findall("boundaryConditions/boundaryCondition")}
    require(len(bc) == 43 and bc[1].tag == "Flow-FromFile" and bc[1].findtext("prescribe") == "total"
            and float(bc[1].findtext("freq")) == 1/T, "mismatched inlet")
    segments = {}
    for v in doc.findall("vessels/vessel"):
        i = int(v.get("Id"))
        require(i not in segments and v.findtext("geometry/geometryType") == "cone"
                and v.findtext("compliance/complianceType") == "Laplace3"
                and v.findtext("compliance/As") == "None"
                and float(v.findtext("compliance/Ps")) == PD
                and float(v.findtext("compliance/externalPressure")) == 0
                and v.findtext("fluid/applyGlobalFluid") == "True", f"unexpected vessel {i}")
        children = tuple(int(d) for key in ("leftDaughter", "rightDaughter")
                         if (d := v.findtext("topology/"+key)) not in ("None", "-1"))
        rcr = ()
        if not children:
            outlet = bc[i]
            rcr = tuple(float(outlet.findtext(key)) for key in ("Z", "Rc", "C"))
            require(outlet.tag == "Windkessel-3Elements" and min(rcr) > 0
                    and sum(rcr[:2]) == float(outlet.findtext("Rtotal")), f"invalid RCR {i}")
        geometry = tuple(float(v.findtext("geometry/"+key)) for key in
                         ("length", "radiusProximal", "radiusDistal"))
        require(min(geometry) > 0, f"invalid dimensions {i}")
        segments[i] = Segment(v.get("name"), *geometry, children, rcr)
    require(sorted(segments) == list(IDS) and {i for i in IDS if segments[i].rcr} == set(bc)-{1},
            "wrong vessel or terminal roster")
    pairs = endpoints(segments)
    require(len({tn for sn, tn in pairs.values()}) == 92, "wrong graph size")
    return segments


def tables(folder, segments):
    """Independently read the printed supplement. Length cm, radii mm, SI RCR scaled."""
    from pypdf import PdfReader
    pages = PdfReader(check(folder/TABLES, TABLES)).pages
    seen = set()
    max_speed_error = 0.
    for page in pages[1:]:
        for line in page.extract_text().splitlines():
            if "→" not in line or not line[0].isdigit():
                continue
            parts = line.replace("→", " ").split()
            i = int(parts[0])
            s = segments[i]
            n = 5+len(s.rcr)
            vals = list(map(float, parts[-n:]))
            name = " ".join(parts[1:-n])
            require(i not in seen and name == ("Intercostal Artery" if i == 26 else s.name),
                    f"mismatched table label {i}")
            seen.add(i)
            actual = [100*s.length, 1000*s.rp, 1000*s.rd]
            actual.extend(k*f for k, f in zip(s.rcr, (1e-9, 1e-9, 1e10)))
            require(all(abs(x-y) < 1e-10 for x, y in zip(actual, vals[:3]+vals[5:])),
                    f"table/XML mismatch at {i}")
            for r, printed in zip((s.rp, s.rd), vals[3:5]):
                speed = math.sqrt(2*(K1*math.exp(K2*r)+K3)/(3*RHO))
                max_speed_error = max(max_speed_error, abs(speed-printed))
    require(seen == set(IDS) and max_speed_error <= .005, "incomplete table or wavespeed mismatch")
    return max_speed_error


def archive(folder):
    import h5py
    return h5py.File(check(folder/HDF, HDF), "r")


def fields(file):
    groups = {int(name.rsplit(" ", 1)[-1]): obj for name, obj in file["vessels"].items()}
    require(len(file["vessels"]) == len(groups) == 96 and set(groups) == set(IDS), "wrong HDF roster")
    return groups


def inlet(file, mode="combined"):
    """Periodic linear interpolation through prescribed inlet samples only."""
    import numpy as np
    require(mode in ("combined", "first"), "inlet must be combined or first")
    clock = file["VascularNetwork/simulationTime"][:].astype(float)
    q = fields(file)[1]["Qsol"][:, 0].astype(float)
    mask = clock < (3*T if mode == "combined" else T)
    data = np.column_stack((clock[mask] % T, q[mask]))
    data = data[np.argsort(data[:, 0])]
    require(abs(data[0, 1]) < 1e-18 and data[0, 0] == 0., "unexpected initial flow")
    data[0, 1] = 0.
    data = np.vstack((data, [T, 0.]))
    require(np.all(np.isfinite(data)) and np.min(np.diff(data[:, 0])) > 0., "invalid inlet phases")
    return data


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    ap.add_argument("--fetch", action="store_true", help="download missing pinned source files")
    args = ap.parse_args()
    if args.fetch:
        fetch(args.directory)
    for key in SOURCES:
        check(args.directory/key, key)
    speed = tables(args.directory, model(args.directory))
    with archive(args.directory) as file:
        print(f"Verified 96 segments and 42 RCRs. Maximum c difference {speed:.6g} m/s. "
              f"Periodic inlet has {len(inlet(file))} samples including closure.")
