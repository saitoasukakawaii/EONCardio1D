"""Read Figure 4 model panels at their source resolution, without rescaling
amplitudes to Table 6. The period ends at the 0.8 s tick, before the frame.
"""

import argparse
from pathlib import Path

import fitz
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


def digitize(pdf, out):
    check(pdf, "1042b0c2d16da64111ad955691e77c814012d92c91d65f05b85c6211e5f37fb7")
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
            print(name, *(round(float(z), 3) for z in (v.min(), v.mean(), v.max())))
    with out.open("x") as f:
        np.savetxt(
            f,
            np.array(list(data.values())).T,
            header=",".join(data),
            comments="",
            delimiter=",",
            fmt="%.10g",
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ("pdf", "out"):
        p.add_argument(name, type=Path)
    digitize(**vars(p.parse_args()))
