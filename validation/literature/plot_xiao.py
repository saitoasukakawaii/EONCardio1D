"""Generate a self-contained Chinese comparison plate from native results and the author PDF."""
import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from audit_xiao import check_case, face_traces, balance
from xiao_diastole import diagnostic
from xiao_figures import SITES, extract

INK, DIM, GRID = "#17324A", "#486178", "#DCE5EB"
ORIGINAL, FIT, RED = "#007D73", "#A85813", "#995795"


def plot(folder, refs, font):
    signals, extrema = {}, {}
    for key in ("g1", "xiao"):
        cfg, _ = check_case(folder/key, key)
        time, traces, _ = face_traces(folder/key, cfg)
        _, stats = balance(folder/key, cfg, traces)
        signals[key] = time, traces
        extrema[key] = (stats["aorta_pd_pa"]*.001, stats["aorta_ps_pa"]*.001)
        if key == "g1":
            _, phases = diagnostic(cfg, time, traces)

    scale = 2
    width, height = 1650, 1420
    im = Image.new("RGB", (width*scale, height*scale), "white")
    draw = ImageDraw.Draw(im)

    @lru_cache(None)
    def face(size):
        return ImageFont.truetype(str(font), size*scale)

    def text(x, y, label, size=22, color=INK, anchor="lm"):
        draw.text((x*scale, y*scale), label, fill=color, anchor=anchor, font=face(size))

    def line(points, color=GRID, w=1):
        draw.line([(round(x*scale), round(y*scale)) for x, y in points], fill=color, width=w*scale)

    def dot(x, y, color=INK, r=4):
        draw.ellipse(((x-r)*scale, (y-r)*scale, (x+r)*scale, (y+r)*scale), fill=color)

    text(55, 59, "Xiao 2014    |    原表负载和压力再标定的差异", 39)
    text(56, 115, "20 段主动脉    /    901 个单元    /    时间步 0.05 ms    /    第 25 个周期按原相位对齐", 23, DIM)
    dot(67, 176, INK, 5)
    text(91, 176, "图 13 一维虚线端点", 23)
    for x, color, label in [(435, RED, "图 13 三维曲线"), (822, ORIGINAL, "表 IV 负载正算"),
                            (1208, FIT, "按正文压力再标定")]:
        line([(x, 176), (x+48, 176)], color, 4)
        text(x+65, 176, label, 23)

    def panel(x, y, name, title, ticks):
        w, h = 662, 249
        text(x-50, y-45, name[1]+"    "+title, 25)
        vessel, end = SITES[name[1]]
        is_p = name[0] == "P"

        def xy(t, v):
            return (x+w*t/.955, y+h*(ticks[-1]-v)/(ticks[-1]-ticks[0]))

        for tick in ticks:
            yy = xy(0., tick)[1]
            line([(x, yy), (x+w, yy)], GRID if tick else "#96AFC2")
            text(x-13, yy, f"{tick:g}", 19, DIM, "rm")
        for t in [0., .2, .4, .6, .8, .955]:
            xx = xy(t, 0)[0]
            text(xx, y+h+25, f"{t:g}", 18, DIM, "mm")
        line([(x, y), (x, y+h), (x+w, y+h)], DIM)
        line([xy(t, v) for t, v in refs[name]["red"]], RED, 3)
        for key, color in [("xiao", FIT), ("g1", ORIGINAL)]:
            t, fields = signals[key]
            wave = fields[vessel][name[0]][:, end]*(.001 if is_p else 1.e6)
            line([xy(a, b) for a, b in zip(t, wave)], color, 3)
        for t, value in refs[name]["black"]:
            dot(*xy(t, value), INK, 2.5)

    panel(105, 273, "PA", "升主动脉入口压力（kPa）", [8, 10, 12, 14, 16])
    panel(911, 273, "QB", "头臂干出口流量（mL/s）", [-10, 0, 10, 20, 30, 40, 50])
    panel(105, 636, "PH", "右髂动脉出口压力（kPa）", [8, 10, 12, 14, 16, 18])
    panel(911, 636, "QH", "右髂动脉出口流量（mL/s）", [-20, 0, 20, 40, 60, 70])
    text(825, 955, "周期内时间（s）", 22, DIM, "mm")
    line([(55, 992), (1595, 992)])
    text(55, 1042, "腹主动脉末端压力（kPa）", 26)
    text(864, 1042, "式（28）与表 IV 正算的平均相对压力误差", 26)
    text(500, 1097, "舒张压", 22, DIM, "rm")
    text(705, 1097, "收缩压", 22, DIM, "rm")
    text(1285, 1097, "收缩期", 22, DIM, "rm")
    text(1525, 1097, "舒张后段", 22, DIM, "rm")
    for j, (label, color, vals) in enumerate([("正文目标", INK, (9.5, 16.8)),
                                             ("表 IV 负载", ORIGINAL, extrema["g1"]),
                                             ("再标定", FIT, extrema["xiao"])]):
        y = 1151+j*55
        text(55, y, label, 24, color)
        text(500, y, f"{vals[0]:.3f}", 24, color, "rm")
        text(705, y, f"{vals[1]:.3f}", 24, color, "rm")
        segment, site = [("Ao4", "胸主动脉"), ("Ao10", "腹主动脉"), ("R_iliac", "右髂动脉")][j]
        text(864, y, site, 24)
        for phase, xpos in [("systole", 1285), ("late", 1525)]:
            val = next(r["eq28_percent"] for r in phases if r["segment"] == segment and r["phase"] == phase)
            text(xpos, y, f"{val:.2f}%", 24, INK, "rm")
    line([(55, 1312), (1595, 1312)])
    text(55, 1363, "图 13 的参照值来自矢量图读数。式（28）使用实算末端流量和周期初压解。数值模型对照仅供研究。", 21, DIM)
    return im.resize((width, height), Image.Resampling.LANCZOS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "paper", "image"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/STHeiti Medium.ttc"))
    args = parser.parse_args()
    plot(args.folder, extract(args.paper), args.font).save(args.image)
