"""Render the archived multi-resolution measurements with Matplotlib."""
from ast import literal_eval
import csv
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import ScalarFormatter

here = Path(__file__).resolve().parent
ink, teal, red, blue, muted = "#163349", "#047966", "#c4502a", "#395ba0", "#526d81"
font = next((s for s in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei")
             if s in font_manager.get_font_names()), "sans-serif")
mpl.rcParams.update({"font.family": font, "font.size": 10, "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#b8c8d0",
                     "text.color": ink, "axes.labelcolor": ink, "xtick.color": muted, "ytick.color": muted,
                     "legend.frameon": False})
fig, axes = plt.subplots(2, 2, figsize=(13, 8.7))
fig.subplots_adjust(left=.085, right=.96, bottom=.09, top=.825, hspace=.54, wspace=.3)
fig.text(.044, .922, "一维血流   /   含摩擦网络、波前事件与全隐式端口", fontsize=20, weight="bold")
fig.text(.044, .874, "验证范围    /    三管渐缩分叉    ·    同族双激波    ·    刚性非对称 Y 管    ·    三端口八腔闭环", color=muted)
lines = (here/"verified-checks.txt").read_text().splitlines()


def panel(i, title, x, y):
    ax = axes.flat[i]
    ax.set_title(title, loc="left", pad=12, weight="bold", fontsize=12)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.grid(True, alpha=.44, color="#c6d6df")
    ax.set_axisbelow(True)
    return ax

def curve(ax, key, label, grids, style, color):
    row, = [r for r in lines if r.startswith(key+" errors")]
    value,p = map(literal_eval,row.split(" errors ")[1].split(" orders "))
    ax.loglog(grids,value,style,lw=2,color=color,label=f"{label}   {p[-1]:.2f} 阶")
    ax.set_xticks(grids)
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())


a = panel(0,"01   含摩擦渐缩网络的面积扰动","每支单元数 N，细网格为 2N","相对 L1 误差")
curve(a,"cell_entropy_rk4 viscous dA","摩擦分裂",[100,200,400],"o-",blue)
curve(a,"cell_entropy_drag4 viscous dA","同步积分",[100,200,400],"s-",teal)
a.legend(loc="lower left")

a = panel(1,"02   激波合并与到达分叉的时刻误差","从左至右依次为粗、中、细网格","绝对偏差 (μs)")
for offset,name,first,color in [(0,'merge N',-3,blue),(3,'transmission N',-4,teal)]:
    pairs = [list(map(float,l.split()[first:first+2])) for l in lines if l.startswith(name)]
    for j in range(2):
        a.bar([x+offset+(j-.5)*.38 for x in range(3)], [r[j]*1e6 for r in pairs],
              width=.36,color=color,alpha=.35 if j==0 else 1,
              label=('合并' if not offset else '分叉')+('原始' if not j else '修正'))
a.set_xticks(list(range(6)),[240,480,960,100,200,400])
a.axvline(2.5,color=muted,ls=":",lw=1)
a.set_yscale('log')
a.set_ylim(.1,10000)
a.legend(ncol=2,fontsize=9)

a = panel(2,"03   第四层网格复核推翻了部分初判","母管半径（格距数）","相对第三级的 K 变化 (%)")
with (here/'cfd/grid_runs.csv').open() as f:
    data = list(csv.DictReader(f))
for i,branch,color,style in [(1,1,blue,'o-'),(9,1,teal,'s-'),(4,1,red,'^-'),(4,2,red,'v--')]:
    series = sorted((float(r['R']),float(r[f'K{branch}'])) for r in data
                    if int(r['geometry'])==i and float(r['drho'])==.0016 and
                    r['case'].endswith('mirror') and float(r['R']) in (10,14,19.6,27.44))
    a.plot([r for r,k in series],[100*(k/series[2][1]-1) for r,k in series],style,
           color=color,lw=1.9,label=f"几何 {i}  支路 {branch}")
a.set_xticks([10,14,19.6,27.44])
a.axhspan(-5,5,color=teal,alpha=.07)
a.legend(ncol=2,fontsize=9)

a = panel(3,"04   三端口全网络的光滑收敛阶","每支单元数 N，时间步长按 N 的平方反比缩小","相对 L1 误差")
for key,label,style,color in [('dA','面积','o-',blue),('Q','流量','^--',muted),
                              ('ports','端口','s-.',teal),('volumes','腔室','d-',red)]:
    curve(a,"fv4_port network "+key,label,[24,48,96],style,color)
a.legend(ncol=2,fontsize=9,loc="lower left")
fig.savefig(sys.argv[1] if len(sys.argv)>1 else here/'verified.png',dpi=150)
