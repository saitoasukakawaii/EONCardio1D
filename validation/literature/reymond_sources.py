"""Recover numerical inputs and independent comparison targets from EPFL TH5029.

Only the reader, hashes, assumptions and derived statistics are distributed.
Requires the original thesis for every extraction. Graph labelling is separate.
"""

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

import numpy as np

SHA256 = "510a13c4087a736100a8dec2367c5cc17923a09082d5613f990c416707976feb"
JOURNAL_SHA256 = "b596ad7a84dcdc9e4bf2af5dd56748aeb255fda1716ad327f40b131733b56960"
URL = "https://infoscience.epfl.ch/bitstreams/563c43b7-69ad-4513-a4c6-5c1aec84f091/download"

# Figure and panel -> (quantity, segment, approximate fractional position).
# Predeclared. No alignment by simulated value, time shift or amplitude fit.
SITES = {
    "4A": ("Q", 95, .5), "4B": ("Q", 18, .5), "4C": ("Q", 41, .5),
    "4D": ("Q", 42, .5), "4E": ("Q", 46, .5), "4F": ("P", 8, .5),
    "5A": ("Q", 70, .5), "5B": ("P", 87, .5), "5C": ("Q", 6, .5),
    "5D": ("Q", 12, .5), "5E": ("Q", 5, .5), "5F": ("P", 5, .5),
}

# panel: reference time bar end ticks, axis x, y(bottom,top), ordinate values, search limits
PANELS = {
    "4A": (84.5,319.5,69,304,215,0,500,211,321),
    "4B": (683,930,659,304,215,0,300,211,318),
    "4C": (132.5,379.5,121,626,555,0,150,566,645),
    "4D": (618.5,853,610,630,559,0,50,562,643),
    "4E": (90,324.5,67,942,871,0,25,886,952),
    "4F": (692.5,927,661,942,871,80,120,862,954),
    "5A": (208,437.5,184,249,171,2,4,201,272),
    "5B": (610.5,839.5,599,248,200,80,120,192,260),
    "5C": (79.5,309,58,605,522,1,3,517,621),
    "5D": (714.5,943.5,706,618,503,2,10,498,632),
    "5E": (194.5,423.5,175,999,884,0,20,868,1006),
    "5F": (597.5,827,574,1006,945,80,120,935,1013),
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lines(pdf, page):
    return [" ".join(x.split()) for x in pdf.pages[page - 1].extract_text().splitlines()
            if x.strip()]


def table2(pdf):
    rows = lines(pdf, 42)
    rows = rows[next(i for i, x in enumerate(rows) if x.startswith("Ascending")):]
    rows += [s for s in lines(pdf, 43) if s.startswith("ICA distal")]
    if len(rows) != 65:
        raise ValueError("Table 2 row count")
    result = {}
    for s in rows:
        # Strip footnotes, then take the numeric fields at the end of the line.
        m = re.search(r"(?<!\S)\d[.\d/]*(?:\s+[.\d/]+){5,}\s*$", re.sub(r"\([^)]*\)", " ", s))
        if not m:
            raise ValueError("unreadable Table 2 row")
        data = m[0].split()
        if len(data) in (7, 9):  # vessel name ends with a digit
            data = data[1:]
        if len(data) not in (6, 8):
            raise ValueError("Table 2 column count")
        ids = data[0].split("/")
        for j, key in enumerate(ids):
            i = int(key)
            if i in result or any(len(x.split("/")) > len(ids) for x in data):
                raise ValueError("Table 2 pairing")
            record = [float(x.split("/")[j if "/" in x else 0]) for x in data[1:]]
            if not all(np.isfinite(record)) or min(record) <= 0:
                raise ValueError("Table 2 physical parameter")
            result[i] = record + ([0., 0.] if len(record) == 5 else [])
    if set(result) != set(range(1, 104)) or sum(v[-1] > 0 for v in result.values()) != 47:
        raise ValueError("Table 2 vessel or terminal count")
    return dict(sorted(result.items()))


def targets(pdf):
    # Tables 4 and 5 contain three or four pairs (measured, model).
    out = {}
    for page, tags, pairs in ((47, "4A 4B 4C 4D 4E 5E 5D 5C 5A", 3),
                              (49, "4F 5F 5B", 4)):
        rows = [x.split()[-2*pairs:] for x in lines(pdf, page)
                if re.search(r"(?:-?\d+\.?\d* ){3,}", x)]
        for tag, row in zip(tags.split(), rows, strict=True):
            v = np.array(row, dtype=float).reshape(pairs, 2)
            out[tag] = dict(measured=v[:, 0].tolist(), model=v[:, 1].tolist())
    effects = {}
    # Table 6 absolute RMS differences. Some printed percentages do not agree
    # with the reported means, so these are not used for normalization.
    for x in lines(pdf, 52):
        if re.match(r"^[+-] [+-] [+-] ", x):
            key = "".join("1" if c == "+" else "0" for c in x.split()[:3])
            v = [float(n) for n in x.split()[3::2]]
            if len(v) != 6 or key in effects:
                raise ValueError("Table 6 entries")
            effects[key] = v
    if set(effects) != {"100", "010", "001", "111"}:
        raise ValueError("Table 6 rows")
    return out, effects


def plates(page):
    from PIL import Image
    arrays=[]
    # PDF places small horizontal strips of mixed resolution in top-down order.
    for label in re.findall(rb"/(Im[0-9]+) Do",page.get_contents().get_data()):
        key="/"+label.decode()
        raw=page['/Resources']['/XObject'][key]
        cs=raw.get("/ColorSpace")
        if cs and cs.get_object()[0]=="/Indexed":
            table=np.frombuffer(cs.get_object()[-1].get_object().get_data(),dtype=np.uint8)[::3]
            idx=np.frombuffer(raw.get_data(),dtype=np.uint8).reshape(raw['/Height'],raw['/Width'])
            arr=Image.fromarray(table[idx])
        else:
            arr=page.images[key].image.convert("L")
        if arr.width!=946:
            arr=arr.resize((946,round(946*arr.height/arr.width)+1), Image.Resampling.LANCZOS)
        arrays.append(np.array(arr))
    return np.vstack(arrays)


def elastance(img):
    """Track the upper (isovolumic) curve in Fig. 1B across crossing labels."""
    x0, peak = 536.5, 664.
    # Approximate image locations define a corridor only, in pixels.
    path = np.array([
        [538, 235], [546, 226], [554, 210], [562, 194], [570, 176], [578, 160],
        [586, 144], [594, 126], [602, 110], [610, 93], [618, 80], [626, 69],
        [634, 61], [642, 55], [650, 50], [658, 50], [666, 50], [674, 63],
        [682, 89], [690, 124], [698, 160], [706, 187], [714, 208], [722, 221],
        [730, 230], [738, 236], [746, 239], [754, 241], [762, 242], [827, 242],
    ])
    x = np.arange(538, 828)
    y = np.arange(img.shape[0])[:, None]
    ink = 255. - img[:, x]
    ink *= np.abs(y - np.interp(x, *path.T)) < 7.
    # The measured trace is light grey. Separate the dark line during ejection.
    dark = (x > 559) & (x < 658) & (ink.max(axis=0) > 120.)
    ink[:, dark] = np.maximum(0., ink[:, dark] - 120.)
    if np.min(ink.sum(axis=0)) <= 0:
        raise ValueError("Fig. 1B tracking")
    level = (ink*y).sum(axis=0) / ink.sum(axis=0)
    t = (x - x0) * .340 / (peak - x0)
    low, high = np.median(level[x > 770]), np.median(level[(x >= 650) & (x <= 664)])
    amp = np.clip((low - level) / (low - high), 0., 1.)
    if abs(t[np.argmax(amp)] - .340) > .05:
        raise ValueError("Fig. 1B peak")
    # Normalize to the stated Emin and Emax and close the diastolic seam.
    times = np.r_[0., t, .8]
    bounded = .08 + 2.52*np.r_[amp[0], amp, amp[0]]
    # Independent convention. Read EN* against the two axis ticks and
    # multiply directly by Emax. Include a one-pixel baseline sensitivity.
    y = np.r_[level[0], level, level[0]]
    scaled = [2.6*(252.12+delta-y)/(252.12+delta-48.46) for delta in (0.,-1.,1.)]
    return np.column_stack((times, bounded)), np.column_stack((times, *scaled))


def measure(img, panel):
    x0, x1, axis, lo, hi, low, high, top, bottom = PANELS[panel]
    def tick(y):
        a = 255. - img[y-3:y+4, axis-4:axis-1]
        return y + np.arange(-3, 4) @ a.sum(axis=1) / a.sum()
    yl, yh = tick(lo), tick(hi)
    x = np.arange(round(x0), round(x1)+1)
    ink = 255. - img[top:bottom, x]
    ypix = np.arange(top,bottom)[:,None]
    # The aortic callout crosses the last columns of 4A. A volunteer
    # recording above the model row extends into 4F near the first trough.
    if panel=="4A":
        ink[(x>=300) & (ypix<270)] = 0.
    if panel=="4F":
        ink[(x<766) & (ypix<882)] = 0.
    for col in ink.T:
        if np.max(np.diff(np.flatnonzero(col>15)),initial=0)>2:
            raise ValueError("Fig. "+panel+" separated strokes")
    valid = ink.max(axis=0) >= 85.
    j = np.flatnonzero(valid)
    if (len(j) < 215 or np.max(np.diff(j)) > 1 or j[0] > 2 or len(x)-1-j[-1] > 4):
        raise ValueError("Fig. " + panel + " ink coverage")
    trace = np.arange(top, bottom) @ ink[:, valid] / ink[:, valid].sum(axis=0)
    # Bar width represents 0.8 seconds, crop margin filled at nearest value.
    y = np.interp(x0 + (x1-x0)*np.arange(800)/800., x[valid], trace)
    step = (high-low)/(yl-yh)
    if abs(y[0]-y[-1])>2. or np.max(np.abs(np.diff(y)))>5.:
        raise ValueError("Fig. "+panel+" discontinuity")
    return low + (yl-y)*step, dict(valid_columns=len(j),
                                  held_columns=[int(j[0]), int(len(x)-1-j[-1])],
                                  units_per_pixel=step)


JOURNAL = {
    # First and last column of the 0.8 s scale bar. Approximate axis and
    # scan window in normalized screen coordinates (907 px nominal width).
    "4A": (163,685,57,246,159,150,262),
    "4B": (1490,2040,639,246,159,163,251),
    "4C": (268,818,108,562,492,505,576),
    "4D": (1348,1868,590,566,496,504,576),
    "4E": (173,696,55,870,800,816,878),
    "4F": (1511,2033,641,870,800,793,883),
    "5A": (863,1887,167,215,141,181,237),
    "5B": (2651,3674,570,214,168,165,224),
    "5C": (292,1316,44,557,478,475,571),
    "5D": (3113,4137,675,571,459,456,578),
    "5E": (801,1824,157,935,826,809,946),
    "5F": (2593,3617,546,943,884,872,949),
}

def journal_trace(gray, tag):
    start,end,axis,b,t,lo,hi = JOURNAL[tag]
    k=gray.shape[1]/907.
    def tick(v):
        x=round(k*(axis-3.5))
        yy=np.arange(round(k*(v-4)),round(k*(v+4)))
        ink=255.-gray[yy,x]
        return np.average(yy,weights=np.maximum(ink-40.,0.))
    y0,y1=tick(b),tick(t)
    top,bottom=round(k*lo),round(k*hi)
    x=np.arange(start,end+1)
    y=np.arange(top,bottom)
    ink=np.maximum(220.-gray[top:bottom,start:end+1],0.)
    if tag=="4A": ink[(x>270*k)&(y[:,None]<210*k)]=0.
    if tag=="4F": ink[(x<749*k)&(y[:,None]<816*k)]=0.
    keep=ink.max(0)>95.
    for col in ink.T:
        if np.max(np.diff(np.flatnonzero(col>45.)),initial=0)>4:
            raise ValueError("split ink "+tag)
    valid=np.flatnonzero(keep)
    if (len(valid)<.95*len(x) or np.max(np.diff(valid))>1):
        raise ValueError("journal trace coverage "+tag)
    yy=np.interp(start+(end-start)*np.arange(800)/800.,x[keep],y@ink[:,keep]/ink[:,keep].sum(0))
    if abs(yy[0]-yy[-1])>2.*k or np.max(np.abs(np.diff(yy)))>5.*k:
        raise ValueError("journal trace discontinuity "+tag)
    low,high=PANELS[tag][5:7]
    return low+(high-low)*(y0-yy)/(y0-y1)


def verify_journal(path, table, targets, effects):
    """Independent text check against the printed AJP paper, pp. H213, H216, H219."""
    from pypdf import PdfReader
    if digest(path) != JOURNAL_SHA256:
        raise ValueError("Expected Reymond et al. 2009, AJP 297, H208–H222")
    pdf = PdfReader(path)
    text = lines(pdf, 6)
    start = next(i for i, row in enumerate(text) if row.startswith("Ascending aorta"))
    seen = set()
    for row in text[start:start+65]:
        data = re.sub(r"(?<=\d)\s*[a-j](?:,[a-j])*,?(?=\s)", "", row)
        # Consume from the right to avoid interpreting numerals in the name.
        vals = []
        for col in reversed(data.split()):
            if not re.fullmatch(r"[\d./]+", col):
                break
            vals.insert(0, col.split("/"))
        fields = vals[-8:] if len(vals) >= 8 else vals[-6:]
        for j, vessel in enumerate(fields[0]):
            v = int(vessel)
            nums = [float(f[j if len(f) > 1 else 0]) for f in fields[1:]]
            if len(nums) == 5:
                nums += [0., 0.]
            if v in seen or table[v] != nums:
                raise ValueError(f"Table 2 mismatch at vessel {v}")
            seen.add(v)
    if seen != set(table):
        raise ValueError("published vessel count")
    rows = [s.replace("/H11002", "-") for s in lines(pdf, 9)]
    for k, record in targets.items():
        values = [n for pair in zip(record["measured"], record["model"]) for n in pair]
        if sum(match_values(x, values) for x in rows) != 1:
            raise ValueError("journal scalar mismatch at " + k)
    cases = {}
    for row in lines(pdf, 12):
        if row.startswith("/H1100") and row.count("%") == 6:
            key = "".join("1" if c == "1" else "0" for c in re.findall(r"/H1100([12])", row))
            cases[key] = [float(x) for x in row.split()[-12::2]]
    if cases != effects:
        raise ValueError("published Table 6 mismatch")
    plates = {"4": np.asarray(pdf.pages[7].images[0].image.convert("L")),
              "5": np.asarray(pdf.pages[9].images[0].image.convert("L"))}
    if plates["4"].shape!=(2016,2041) or plates["5"].shape!=(4421,4138):
        raise ValueError("unexpected journal figure resolution")
    return {tag:journal_trace(plates[tag[0]],tag) for tag in JOURNAL}


def match_values(x, values):
    try:
        return list(map(float, x.split()[-len(values):])) == values
    except ValueError:
        return False


def read(path, out, journal=None):
    from pypdf import PdfReader

    if digest(path) != SHA256:
        raise ValueError("Expected EPFL TH5029.pdf")
    pdf = PdfReader(path)
    table = table2(pdf)
    ref, effects = targets(pdf)
    second = verify_journal(journal, table, ref, effects) if journal else {}
    e, axes = elastance(plates(pdf.pages[39]))
    images = {"4": plates(pdf.pages[47]), "5": plates(pdf.pages[49])}
    traces = [np.arange(800) * .001]
    for tag, site in SITES.items():
        y, m = measure(images[tag[0]], tag)
        traces.append(y)
        scalar = [y.max(), y.min(), y.mean()] + ([np.ptp(y)] if site[0] == "P" else [])
        m.update(extracted=scalar, minus_model=(np.array(scalar)-ref[tag]["model"]).tolist())
        if tag in second:
            z=second[tag]
            discrepancy=float(np.sqrt(np.mean((z-y)**2)))
            if discrepancy>.03*np.ptp(z):
                raise ValueError("disagreement between rasterizations "+tag)
            m.update(journal=[z.max(),z.min(),z.mean()]+([np.ptp(z)] if site[0]=="P" else []),
                     raster_rmse=discrepancy)
        ref[tag].update(digitization=m, site=site)
    out.mkdir(parents=True)
    with (out / "table2.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("id length_mm d1_mm d2_mm D_thousandth_per_mmHg creep R_mmHg_s_per_ml C_1e_5_ml_per_mmHg".split())
        w.writerows([k, *row] for k, row in table.items())
    np.savetxt(out/"elastance.csv", e, delimiter=",", fmt="%.12g",
               header="t_s,E_star_mmHg_per_ml", comments="")
    np.savetxt(out/"axis.csv", axes, delimiter=",", fmt="%.12g",
               header="t_s,E_star_mmHg_per_ml,minus_pixel,plus_pixel", comments="")
    np.savetxt(out/"panels.csv", np.column_stack(traces), delimiter=",", fmt="%.12g",
               header="t_s,"+",".join(SITES), comments="")
    meta = dict(source=URL, doi="10.5075/epfl-thesis-5029", pdf_sha256=SHA256,
                files={p.name: digest(p) for p in sorted(out.glob("*.csv"))},
                verified_journal_sha256=JOURNAL_SHA256 if journal else None,
                panels=ref, effects=effects)
    (out/"sources.json").write_text(json.dumps(meta, indent=2, allow_nan=False)+"\n")
    for k, r in ref.items():
        print(k, "model", r["model"], "Fig.", np.round(r["digitization"]["extracted"], 2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("thesis", type=Path)
    p.add_argument("folder", type=Path)
    p.add_argument("--journal", type=Path)
    args = p.parse_args()
    read(args.thesis, args.folder, args.journal)
