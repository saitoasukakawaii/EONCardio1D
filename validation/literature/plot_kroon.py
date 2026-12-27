#!/usr/bin/env python3
"""Render unadjusted Kroon comparisons. Optional dependencies Pillow and CJK font."""
import argparse
import csv
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from kroon_network import load_case, station_slices


INK, GRAY, RULE = "#102f43", "#486173", "#dbe4ea"
ORANGE, TEAL, DARK = "#b45012", "#007869", "#142d49"


def plot(source, out, font):
    width, height, scale = 1600, 1090, 2
    im = Image.new("RGB", (width*scale, height*scale), "white")
    d = ImageDraw.Draw(im)
    @lru_cache(None)
    def face(size):
        return ImageFont.truetype(str(font), size*scale)
    def text(x, y, label, size=21, color=INK, anchor="lm"):
        d.text((x*scale, y*scale), label, font=face(size), fill=color, anchor=anchor)
    def line(points, color=RULE, w=1):
        d.line([(round(scale*x), round(scale*y)) for x, y in points], fill=color, width=scale*w)
    def dot(x, y, color, r=4):
        d.ellipse(((x-r)*scale, (y-r)*scale, (x+r)*scale, (y+r)*scale), fill=color)
    def panel(x, y, label, xticks, yticks, log=False, labels=None):
        text(x-46, y-53, label, 26)
        def project(a, b):
            transform = np.log10 if log else float
            return (x+630*(a-xticks[0])/(xticks[-1]-xticks[0]),
                    y+260*(1-(transform(b)-transform(yticks[0])) /
                           (transform(yticks[-1])-transform(yticks[0]))))
        for value in yticks:
            h = project(xticks[0], value)[1]
            text(x-15, h, f"{value:g}", 19, GRAY, "rm")
            line([(x, h), (x+630, h)])
        for tick, value in enumerate(xticks):
            u = project(value, yticks[0])[0]
            text(u, y+284, labels[tick] if labels else f"{value:g}", 19, GRAY, "mm")
        line([(x, y), (x, y+260), (x+630, y+260)], GRAY)
        def curve(xx, yy, color, points=False, join=True):
            pts = [project(a, b) for a, b in zip(xx, yy, strict=True)]
            if join:
                line(pts, color, 3)
            if points:
                for a, b in pts:
                    dot(a, b, color, 5 if join else 4)
        return curve

    text(54, 56, "60 段动脉的波形与网格误差", 39)
    text(55, 111, "相同的滞后压力算法，分别使用两条读图入口。上排采用 2.5 mm 网格和 1 ms 时间步。", 23, GRAY)
    for x, label, color in [(866, "Kroon 图 1b 入口", ORANGE), (1120, "Mulder 图 5.2 入口", TEAL),
                            (1395, "图 6 读数", DARK)]:
        if color == DARK:
            for a in range(3):
                dot(x+a*13, 56, color)
        else:
            line([(x, 56), (x+33, 56)], color, 4)
        text(x+43, 56, label, 20, color)

    phases = [0., .2, .4, .6, .8, 1.]
    upper = [panel(104, 224, "左尺动脉末端压力（kPa）", phases, [5, 10, 15, 20, 25, 30]),
             panel(903, 224, "前交通动脉近端流量（mL/s）", phases,
                   [-.2, -.1, 0., .1, .2, .3, .4, .5])]
    for origin, color in [("inlet", ORANGE), ("inlet_mulder", TEAL)]:
        mesh, wave, _ = load_case(out/(origin+"-pressure-01"))
        index = dict(station_slices(mesh))
        t = np.linspace(0., 1., len(wave))
        upper[0](t, wave[:, index["v31"].stop-1, 0]/1000, color)
        upper[1](t, wave[:, index["v60"].start, 1]*1e6, color)
    for chart, name, factor in zip(upper, ("ulnar", "acom"), (.001, 1e6)):
        data = np.loadtxt(source/(name+".csv"), delimiter=",", skiprows=1)
        chart(data[:, 0], data[:, 1]*factor, DARK, points=True, join=False)
    for x in (419, 1218):
        text(x, 543, "一个周期内的时间（s）", 20, GRAY, "mm")

    with (out/"grid.csv").open() as f:
        grid = {r["case"]: r for r in csv.DictReader(f)}
    with (out/"sensitivity.csv").open() as f:
        extra = {r["case"]: r for r in csv.DictReader(f)}
    left = panel(104, 656, "固定 1 ms 时的最大流量误差（%，对数刻度）",
                 [0, 1, 2, 3], [.01, .03, .1, .3, 1, 3, 10, 30], True, ["5", "10", "20", "40"])
    right = panel(903, 656, "固定 2.5 mm 时的最大流量误差（%）",
                  [0, 1, 2], [0, 10, 20, 30, 40, 50], labels=["2", "4", "8"])
    for origin, tag, color in [("inlet", "fig1", ORANGE), ("inlet_mulder", "mulder", TEAL)]:
        def value(i, field="q_rel_l2"):
            return float(grid[f"{origin}-pressure-{i:02}"][field])*100
        left(range(4), [float(extra[tag+"_5mm"]["q_rel_l2"])*100, value(2),
                        float(extra[tag+"_20mm"]["q_rel_l2"])*100, value(3)], color, points=True)
        right(range(3), [value(i) for i in (4, 7, 10)], color, points=True)
    left([1, 3], [value(i, "paper_q") for i in (2, 3)], DARK, points=True, join=False)
    right(range(3), [value(i, "paper_q") for i in (4, 7, 10)], DARK, points=True, join=False)
    text(419, 975, "目标网格间距（mm）", 20, GRAY, "mm")
    text(1218, 975, "时间步（ms）", 20, GRAY, "mm")
    line([(55, 1011), (1545, 1011)])
    text(55, 1049, "网格误差按式（18）取全部测点的最大相对二范数。每条线以各自的 2.5 mm、1 ms 结果为参考。图 6 测点位置为估计。", 20, GRAY)
    return im.resize((width, height), Image.Resampling.LANCZOS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("sweep", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/STHeiti Medium.ttc"))
    args = parser.parse_args()
    plot(args.source, args.sweep, args.font).save(args.output)
