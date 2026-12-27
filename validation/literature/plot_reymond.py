"""Plot independent Reymond waveforms and the Table 6 mechanism changes."""
import argparse
import csv
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from reymond_audit import audit
from reymond_network import network, verify_sources
from reymond_sources import SITES
from reymond_study import cases, DRIVES

INK="#162B3F"
DIM="#50677E"
GRID="#DCE5EC"
COLORS=["#132D45", "#C05024", "#047A75", "#7959AF"]


def plot(source,out,results,font):
    meta=verify_sources(source)
    options=dict(cases())
    sim={}
    for k in DRIVES:
        name=k+"-fine"
        sim[k]=audit(out/name/"results",network(source,**options[name])).signals
    ref=np.loadtxt(source/"panels.csv",delimiter=",",skiprows=1)
    with (results/"effects.csv").open() as f:
        rows=list(csv.DictReader(f))
    scale=2
    width,height=1640,1400
    img=Image.new("RGB",(scale*width,scale*height),"white")
    draw=ImageDraw.Draw(img)
    @lru_cache(None)
    def face(sz):
        return ImageFont.truetype(str(font),scale*sz)
    def text(x,y,string,sz=21,color=INK,anchor="lm"):
        draw.text((scale*x,scale*y),string,font=face(sz),fill=color,anchor=anchor)
    def line(points,color=GRID,w=1):
        draw.line([(round(x*scale),round(y*scale)) for x,y in points],fill=color,width=w*scale)
    def dot(x,y,color,r):
        draw.ellipse(((x-r)*scale,(y-r)*scale,(x+r)*scale,(y+r)*scale),fill=color)

    text(54,54,"Reymond 2009    |    心室弹性与动脉波形",38)
    text(55,108,"表 2 几何，静压连接，最大单元长度 2.5 mm，步长 0.25 ms。曲线均按原相位比较。",23,DIM)
    for j,(x,label) in enumerate(zip([57,399,801,1190],
            ["论文图中模型曲线","图 1B 按正文上下限缩放","图 1B 按纵轴换算","以图 4A 驱动下游"])):
        line([(x,169),(x+43,169)],COLORS[j],4 if j else 3)
        if not j:
            dot(x+21,169,COLORS[j],5)
        text(x+56,169,label,22)

    def panel(x,y,tag,name,ticks):
        text(x-53,y-50,tag+"    "+name,25)
        w,h=665,254
        def project(t,v):
            return x+w*t/.8,y+h*(ticks[-1]-v)/(ticks[-1]-ticks[0])
        for b in ticks:
            yy=project(0,b)[1]
            line([(x,yy),(x+w,yy)],GRID if b else "#A5B8C6")
            text(x-12,yy,f"{b:g}",19,DIM,"rm")
        for t in np.linspace(0.,.8,5):
            xx=project(t,0)[0]
            text(xx,y+h+26,f"{t:.1f}",19,DIM,"mm")
        line([(x,y),(x,y+h),(x+w,y+h)],DIM)
        waves=[ref[:,list(SITES).index(tag)+1]]+[sim[k].get(tag) for k in DRIVES]
        for j in (1,2,3,0):
            wave=waves[j]
            if wave is None:
                continue
            if min(wave)<ticks[0] or max(wave)>ticks[-1]:
                raise ValueError("waveform exceeds panel")
            pts=[project(i*.8/len(wave),v) for i,v in enumerate(wave)]
            line(pts,COLORS[j],2 if not j else 3)
            if j==0:
                for a,b in pts[::25]:
                    dot(a,b,COLORS[0],3.5)
        if tag=="4A":
            text(x+364,y+34,"此处仅比较两种心室输入",20,DIM)

    panel(111,264,"4A","升主动脉流量（mL/s）",[-100,0,100,200,300,400,500,600])
    panel(913,264,"4B","胸主动脉流量（mL/s）",[0,80,160,240,320])
    panel(111,655,"4F","桡动脉压（mmHg）",[50,80,110,140,170,200])
    panel(913,655,"5A","大脑中动脉流量（mL/s）",[0,1,2,3,4])
    text(815,976,"周期内时间（s）",20,DIM,"mm")
    line([(55,1008),(1586,1008)])
    text(55,1052,"表 6    各项对胸主动脉流量的影响",27)
    text(604,1053,"与各自弹性、抛物线速度分布对照组的均方根差（mL/s）",21,DIM)
    for y,key,label in [(1114,"100","仅蠕变"),(1166,"010","仅非定常摩擦"),
                        (1218,"001","仅修正对流"),(1270,"111","三项同时启用")]:
        text(56,y,label,21)
        values=[r for r in rows if r["grid"]=="half" and r["signal"]=="v18_q" and
                r["creep"]+r["shear"]+r["convection"]==key]
        numbers=[float(values[0]["paper_RMS"])]+[float(v["RMS"]) for v in values]
        for i,value in enumerate(numbers):
            x=262+i*340
            line([(x,y),(x+217,y)],GRID,7)
            line([(x,y),(x+217*value/16.,y)],COLORS[i],7)
            text(x+231,y,f"{value:.2f}",20,COLORS[i])
    for j,label in enumerate(["论文表 6","正文上下限","图中纵轴","图 4A 给定流量"]):
        text(262+j*340,1319,label,20,COLORS[j])
    text(55,1370,"下表采用 5 mm、0.5 ms 结果。测点取对应血管中点，图 4A 入口不参与下游组的评分。仅供数值复现。",20,DIM)
    return img.resize((width,height),Image.Resampling.LANCZOS)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for key in ("source","out","results","image"):
        cli.add_argument(key,type=Path)
    cli.add_argument("--font",type=Path,default=Path("/System/Library/Fonts/STHeiti Medium.ttc"))
    args=cli.parse_args()
    plot(args.source,args.out,args.results,args.font).save(args.image)
