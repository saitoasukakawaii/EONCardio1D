#!/usr/bin/env python3
"""Render the measured-viscosity comparison. Optional dependencies: Pillow, CJK font."""
import argparse
from functools import lru_cache
import json
import math
from pathlib import Path
import tempfile

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from matthys_wall import setup
from prepare_boileau import Archive, MATTHYS, sha

LABELS = {
    "AorticArchII": "主动脉弓 II", "ThoracicAortaII": "胸主动脉 II",
    "LSubclavianI": "左锁骨下动脉 I", "RIliacFemoralII": "右髂股动脉 II",
    "LUlnar": "左尺动脉", "RAnteriorTibial": "右胫前动脉",
    "RUlnar": "右尺动脉", "Splenic": "脾动脉",
}
INK, GRAY, RULE = "#162f43", "#54697c", "#dae3e9"
ELASTIC, KV = "#bb570b", "#00776d"


def figure(archive, elastic, directory, report, font):
    result = json.loads(report.read_text())["models"]
    signals, stats = [], []
    for name, d in [("elastic", elastic), ("phi-3000", directory/"phi-3000")]:
        run = result[name]["runs"][-1]
        f = d / "native-001" / "waveforms.csv"
        if run["dx_target_m"] != .001 or sha(f.read_bytes()) != run["raw_sha256"]:
            raise ValueError("the report does not describe these waveforms")
        signals.append(np.genfromtxt(f, names=True, delimiter=",")[-828:])
        stats.append(run["sites"])
    traces = {}
    with tempfile.TemporaryDirectory() as tmp:
        inputs = Path(tmp)/"b5"
        sources = Archive(archive)
        from boileau_suite import source_hashes
        source_hashes(sources)
        setup(sources, inputs, "001", None)
        for site in ("ThoracicAortaII", "RAnteriorTibial"):
            traces[site] = np.loadtxt(inputs/f"{site}-Exp_Q.csv", delimiter=",")

    scale = 2
    page = Image.new("RGB", (1540*scale, 1060*scale), "white")
    draw = ImageDraw.Draw(page)

    @lru_cache(None)
    def face(size):
        return ImageFont.truetype(str(font), scale*size)

    def text(x,y,label,size=20,fill=INK,anchor="lm"):
        draw.text((x*scale,y*scale), label, fill=fill, font=face(size), anchor=anchor)

    def line(points, color=RULE, width=1):
        draw.line([(round(x*scale), round(y*scale)) for x,y in points],
                  fill=color, width=round(width*scale), joint="curve")

    def dot(x,y,r,color,ring=False):
        draw.ellipse(tuple(z*scale for z in (x-r,y-r,x+r,y+r)), outline=color,
                     fill="white" if ring else color, width=2*scale)

    text(54,52,"弹性管壁与 Kelvin–Voigt 管壁的实验对照",36)
    text(55,103,"37 段硅胶管网    /    8 个测点    /    1 mm 目标网格    /    第 24 周期",21,GRAY)
    dot(989,64,7,ELASTIC,True)
    text(1009,64,"弹性",22,ELASTIC)
    dot(1123,64,7,KV)
    text(1143,64,"黏弹性  3000 Pa·s",22,KV)
    dot(1370,64,5,INK)
    text(1388,64,"体外实验",22)
    line([(54,140),(1486,140)],INK,2)

    for x,kind,desc,limit in [(276,"P","压力",4.),(924,"Q","流量",28.)]:
        text(x,181,desc+" RMS 误差（%）",23)
        text(x+505,181,"弹性",18,ELASTIC,"rm")
        text(x+581,181,"黏弹性",18,KV,"rm")
        for tick in range(5):
            xx = x + tick*102
            line([(xx,237),(xx,559)])
            text(xx,220,f"{limit*tick/4:g}",17,GRAY,"mm")
        for i,(site,_) in enumerate(MATTHYS):
            y = 259 + i*40
            if kind == "P":
                text(54,y,LABELS[site],21)
            a,b = (s[site][kind]["rms_pct"] for s in stats)
            u,v = x+408*a/limit,x+408*b/limit
            line([(u,y),(v,y)],GRAY,2)
            dot(u,y,6,ELASTIC,True)
            dot(v,y,5,KV)
            text(x+505,y,f"{a:.2f}",19,ELASTIC,"rm")
            text(x+581,y,f"{b:.2f}",19,KV,"rm")

    line([(54,582),(1486,582)],INK)
    for x,(site,trace) in zip((117,883),traces.items()):
        text(x-64,628,LABELS[site]+"流量（mL/s）",23)
        values = [s[site+"_Q"]*1.e6 for s in signals]
        lo, hi = min(y.min() for y in [*values,trace[:,1]]), max(y.max() for y in [*values,trace[:,1]])
        delta = 40 if site=="ThoracicAortaII" else .5
        lo,hi = math.floor(lo/delta)*delta,math.ceil(hi/delta)*delta
        def point(t,q):
            return x+597*t/.827, 899-226*(q-lo)/(hi-lo)
        for q in np.arange(lo,hi+delta/2.,delta):
            _,y = point(0.,q)
            line([(x,y),(x+597,y)],GRAY if q==0 else RULE)
            text(x-13,y,f"{q:g}",17,GRAY,"rm")
        for t in (0., .2, .4, .6, .8):
            xx,_ = point(t,lo)
            text(xx,925,str(round(1000*t)),17,GRAY,"mm")
        for s,y,color in zip(signals,values,[ELASTIC,KV]):
            line([point(t,v) for t,v in zip(s["phase_s"],y)],color,2.6)
        for t,q in trace[::5]:
            dot(*point(t,q),2.4,INK)
        text(x+298,962,"周期内时间（ms）",19,GRAY,"mm")

    line([(54,997),(1486,997)])
    text(54,1027,"实验点每 5 个样本标记一次，误差计算使用全部原始样本。",18,GRAY)
    text(1486,1027,"Boileau et al. (2015)   /   Alastruey et al. (2011)",18,GRAY,"rm")
    return page.resize((1540,1060),Image.Resampling.LANCZOS)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive","elastic","directory","report","output"):
        p.add_argument(arg,type=Path)
    p.add_argument("--font", type=Path, default=Path("/System/Library/Fonts/STHeiti Medium.ttc"))
    a = p.parse_args()
    figure(a.archive,a.elastic,a.directory,a.report,a.font).save(a.output)
