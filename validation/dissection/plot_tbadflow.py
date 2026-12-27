#!/usr/bin/env python3
"""Plot TBADFlow signed pressure extrema and matched net volume fractions."""
import argparse
from functools import lru_cache
import json
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


def figure(report, font):
    ink, gray, line = "#132f46", "#4e6476", "#d8e1e7"
    teal, orange = "#00746b", "#b5450b"
    w, h, scale = 1560, 914, 2
    image = Image.new("RGB", (w*scale, h*scale), "white")
    draw = ImageDraw.Draw(image)

    @lru_cache(None)
    def face(size):
        return ImageFont.truetype(str(font), scale*size)

    def text(x, y, value, size=22, color=ink, anchor="lm"):
        draw.text((scale*x, scale*y), value, font=face(size), fill=color, anchor=anchor)

    def rule(x1, y1, x2, y2, color=line, weight=1):
        draw.line((scale*x1, scale*y1, scale*x2, scale*y2), fill=color, width=scale*weight)

    def marker(x, y, color, r=6, square=False):
        box = ((x-r)*scale, (y-r)*scale, (x+r)*scale, (y+r)*scale)
        if square:
            draw.rectangle(box, fill=color)
        else:
            draw.ellipse(box, fill=color)

    def xp(v):
        return 540+12*v

    def xq(v):
        return 1030+(v-30)*5.5

    text(42, 48, "夹层体外实验与一维模型    /    TBADFlow", 36)
    text(42, 104, "三种破口几何    ·    每腔 72 格    ·    分别用两种 MRI 测得的降主动脉近端总流量驱动", 23, gray)
    rule(42, 147, w-42, 147, ink, 2)
    text(42, 190, "模型", 24)
    text(169, 190, "数据来源", 24)
    text(300, 190, "真腔压减假腔压    /    mmHg", 25)
    text(996, 190, "假腔净分流    /    %", 25)
    marker(1020, 228, teal)
    text(1036, 228, "MRI", 20, teal)
    marker(1120, 228, orange, 6, True)
    text(1135, 228, "模拟", 20, orange)
    text(893, 230, "最小至最大", 19, gray, "mm")
    text(1454, 230, "实测 / 模拟", 19, gray, "mm")
    for i in range(-20, 21, 10):
        rule(xp(i), 258, xp(i), 790, gray if not i else line, 2 if not i else 1)
        text(xp(i), 230, str(i), 18, gray, "mm")
    for i in range(30, 91, 15):
        rule(xq(i), 274, xq(i), 790)
        text(xq(i), 259, str(i), 18, gray, "mm")
    rule(975, 171, 975, 790)
    models = {(r["label"], r["frames"]): r for r in report["grids"] if r["cells"] == 72}
    for i, (label, desc) in enumerate([("OR", "原始"), ("EN", "入口缩小"), ("EX", "出口缩小")]):
        center = 345+178*i
        text(42, center-18, label, 27)
        text(42, center+19, desc, 21, gray)
        ref = report["source_audit"][label]
        for j, (n, name) in enumerate([(0, "导管"), (20, "4D 驱动"), (40, "2D 驱动")]):
            y = center+(j-1)*46
            color = orange if n else teal
            entry = models[label, n] if n else ref
            lo, hi = (entry["delta"][k+"_mmHg"] for k in ("min", "max"))
            text(169, y, name, 21, color)
            rule(xp(lo), y, xp(hi), y, color, 5)
            for v in (lo, hi):
                marker(xp(v), y, color, 5, bool(n))
            text(893, y, f"{lo:+.1f} 至 {hi:+.1f}", 20, color, "mm")
            if n:
                a, b = ref["fl_net_percent"][str(n)], entry["fl_net_percent"]
                rule(xq(a), y, xq(b), y, gray, 2)
                marker(xq(a), y, teal, 8)
                marker(xq(b), y, orange, 7, True)
                text(1454, y, f"{a:.1f} / {b:.1f}", 21, ink, "mm")
        rule(42, center+89, w-42, center+89)
    text(42, 831, "压差范围覆盖五对测点及一整拍。每行的分流对照使用相同 MRI 序列，包含反向流量。", 21)
    text(42, 876, "Zimmermann et al. (2023)    ·    Baeumler & Zimmermann, Stanford TBADFlow v4 (CC BY-NC 4.0)    ·    EONCardio1D", 18, gray)
    return image.resize((w, h), Image.Resampling.LANCZOS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/STHeiti Medium.ttc"))
    args = parser.parse_args()
    figure(json.loads(args.report.read_text(encoding="utf-8")), args.font).save(args.output)
