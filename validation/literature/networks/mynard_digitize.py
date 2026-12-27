"""Read Figure 4 model panels at their source resolution, without rescaling
amplitudes to Table 6. The period ends at the 0.8 s tick, before the frame.
"""

import argparse
from pathlib import Path

import hashlib
import json
import numpy as np
from cases import check

# Panel key, left axis x, baseline y, physical range at 357 px height.
# Q in mL/s and P in mmHg. Paths remain approximate raster extractions.
PANELS = [
    ("Q_AoRt", 720, 558, -100, 600),
    ("Q_DTA(I)", 724, 1081, -50, 350),
    ("Q_AbdAo(V)", 725, 1591, -20, 100),
    ("Q_LCmIliac", 721, 2106, -10, 40),
    ("Q_RCA", 722, 2597, 0, 24),
    ("Q_RICA", 724, 3099, 3, 11),
    ("Q_RMCA(M1)", 721, 3597, 1.5, 4.5),
    ("Q_LAD(III)", 727, 4098, -1, 1.5),
    ("Q_MPA", 2102, 560, -50, 400),
    ("Q_IVC(IV)", 2123, 1088, -20, 100),
    ("Q_SVC(II)", 2112, 1575, -10, 70),
    ("Q_LIV0_0", 2123, 2112, -20, 50),
    ("Q_vMidHep", 2112, 2593, -4, 16),
    ("Q_vHepPort(II)", 2123, 3096, 0, 16),
    ("Q_vLTransSin(III)", 2139, 3609, 0, 3),
    ("Q_CoroSin", 2122, 4105, -6, 10),
    ("P_AoRt", 3458, 555, 75, 125),
    ("P_LBrach", 3458, 1081, 70, 140),
    ("P_RRad", 3458, 1579, 70, 140),
    ("P_RFem", 3462, 2097, 60, 150),
    ("P_LSupTemp", 3462, 2600, 70, 130),
    ("P_MPA", 3458, 3088, 4, 22),
    ("P_LeftAtrium", 3451, 3616, 6.5, 13),
    ("P_RightAtrium", 3454, 4095, 0, 6.5),
]


# Accepted manuscript, model panel pixels are different from the journal PDF.
# Repository item https://hdl.handle.net/11343/58855 (page 50).
MANUSCRIPT = "cd59683ae896bc0e3b3b8985c34154fba26469ed3655e37d7b5483d9324d0cb6"
ORIGINS = [
    (344, 277), (345, 521), (345, 760), (344, 1002), (344, 1231), (345, 1466),
    (344, 1700), (346, 1935), (991, 277), (1001, 525), (996, 753), (1001, 1004),
    (996, 1230), (1001, 1465), (1008, 1706), (1000, 1938), (1626, 275),
    (1626, 522), (1626, 755), (1628, 997), (1628, 1233), (1626, 1461),
    (1623, 1709), (1624, 1933),
]


def centroid(gray):
    ink = 255.-gray.astype(float)
    if ink.sum() < 50:
        raise ValueError("missing figure axis")
    return np.dot(ink, np.arange(len(ink)))/ink.sum()


def manuscript_series(pdf):
    from pypdf import PdfReader

    image = PdfReader(pdf).pages[49].images[0].image
    if image.size != (1890, 1992):
        raise ValueError("unexpected Figure 4 image")
    img = np.asarray(image.convert("L"))
    t = np.arange(800)/1000
    data = {"t_s": t}
    for (name, _, _, low, high), (x, y) in zip(PANELS, ORIGINS, strict=True):
        # The median down a line suppresses intersections with ticks or data.
        dx = centroid(np.median(img[y-130:y-10, x-2:x+3], axis=0))-2
        dy = centroid(np.median(img[y-2:y+3, x+6:x+220], axis=1))-2
        width = centroid(img[y-2, x+218:x+224])+218-dx
        if max(abs(dx), abs(dy)) > .65 or not 220.8 < width < 221.2:
            raise ValueError(f"{name} unexpected axis markers")
        # Stroke order here is dark on light. Do not extend to the outer
        # frame, which lies beyond the 800 ms tick. The first three pixels
        # overlap the vertical axis and use the first readable sample.
        curve = []
        for step in range(3, 222):
            column = img[y-170:y-2, x+step]
            ink = np.flatnonzero(column < 98)
            if not len(ink) or np.any(np.diff(ink) > 4):
                raise ValueError((name, step))
            level = (170.+dy-np.median(ink))/168.
            curve.append(low+(high-low)*level)
        data[name] = np.interp(t, (np.arange(3, 222)-dx)*.8/width, curve)
    return data


def journal_series(pdf):
    import fitz
    with fitz.open(pdf) as doc:
        pix = fitz.Pixmap(doc, doc[7].get_images()[0][0])
        img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(4206, 3969)
        t = np.arange(800) / 1000
        data = {"t_s": t}
        for name, x, y, low, high in PANELS:
            # Skip axis strokes at the left and bottom. The first 8 px
            # are extrapolated as a constant from the first valid column.
            curve = []
            for step in range(8, 473):
                white = np.flatnonzero(img[y - 360 : y - 7, x + step] > 128)
                if not len(white) or np.any(np.diff(white) > 5):
                    raise ValueError((name, step))
                level = (359.5 - np.median(white)) / 357
                curve.append(low + (high - low) * level)
            v = np.interp(t, (np.arange(8, 473) - 0.5) * 0.8 / 471, curve)
            data[name] = v
    return data


def digitize(pdf, out, summary=None):
    source = hashlib.sha256(pdf.read_bytes()).hexdigest()
    if source == MANUSCRIPT:
        data = manuscript_series(pdf)
    else:
        check(pdf, "1042b0c2d16da64111ad955691e77c814012d92c91d65f05b85c6211e5f37fb7")
        data = journal_series(pdf)
    samples = np.array(list(data.values())).T
    if samples.shape != (800, 25) or not np.isfinite(samples).all():
        raise ValueError("invalid panel data")
    for name, v in data.items():
        print(name, *(round(float(z), 3) for z in (v.min(), v.mean(), v.max())))
    with out.open("x") as f:
        np.savetxt(
            f,
            samples,
            header=",".join(data),
            comments="",
            delimiter=",",
            fmt="%.10g",
        )

    if summary is not None:
        report = {
            "doi": "10.1007/s10439-015-1313-8",
            "source": "Melbourne manuscript" if source == MANUSCRIPT else "journal",
            "source_sha256": source,
            "extracted_sha256": hashlib.sha256(out.read_bytes()).hexdigest(),
            "scope": "Figure 4 model panels, approximate digitization at 1 ms. No simulation.",
            "paper_qualified": False,
            "samples": len(samples), "step_s": .001,
            "panels": {
                key: {"unit": "mmHg" if key.startswith("P_") else "mL/s",
                      "min": float(v.min()), "mean": float(v.mean()), "max": float(v.max())}
                for key, v in data.items() if key != "t_s"
            }
        }
        with summary.open("x") as output:
            json.dump(report, output, indent=2, allow_nan=False)
            output.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ("pdf", "out"):
        p.add_argument(name, type=Path)
    p.add_argument("--summary", type=Path)
    digitize(**vars(p.parse_args()))
