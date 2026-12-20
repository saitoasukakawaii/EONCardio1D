"""Usage: python -B validation/shock/plot_extended.py EXE [OUTPUT.png].

Uses the archived CLI metrics and fit table. Recompute the lineage with EXE.
"""
from ast import literal_eval
import csv
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import ScalarFormatter

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]/"tests"))
from shock_local import simulate

ink, teal, red, blue, muted = "#163349", "#047966", "#c4502a", "#395ba0", "#526d81"
font = next((s for s in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei")
             if s in font_manager.get_font_names()), "sans-serif")
mpl.rcParams.update({"font.family": font, "font.size": 10, "axes.unicode_minus": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#b8c8d0",
                     "text.color": ink, "axes.labelcolor": ink, "xtick.color": muted, "ytick.color": muted,
                     "legend.frameon": False})
fig, axes = plt.subplots(2, 2, figsize=(13, 8.7))
fig.subplots_adjust(left=.085, right=.96, bottom=.09, top=.825, hspace=.54, wspace=.3)
fig.text(.044, .922, "一维血流   /   非均质网络与闭环验证", fontsize=20, weight="bold")
fig.text(.044, .874, "分叉光滑波    ·    双激波追及与透射    ·    刚性非对称 Y 管    ·    12 ms 内六次瓣膜切换", color=muted)
lines = (here/"extended-checks.txt").read_text().splitlines()


def panel(i, title, x, y):
    ax = axes.flat[i]
    ax.set_title(title, loc="left", pad=12, weight="bold", fontsize=12)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.grid(True, alpha=.44, color="#c6d6df")
    ax.set_axisbelow(True)
    return ax


ax = panel(0, "01   渐缩三管网络的面积扰动自收敛", "每支粗网格单元数 N，参照网格为 2N", "相对 L1 误差")
for mode, color, marker in [("smooth", blue, "o"), ("rk4", teal, "s")]:
    item, = [l for l in lines if l.startswith("cell_entropy_"+mode+" dA")]
    values, rates = map(literal_eval, item.split(" errors ")[1].split(" orders "))
    ax.loglog([50,100,200], values, marker+"-", color=color, lw=2,
              label=f"{mode.upper()}   末段 {rates[-1]:.2f} 阶")
ax.set_xticks([50,100,200])
ax.xaxis.set_major_formatter(ScalarFormatter())
ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
ax.legend(loc="lower left")


def tracks(root, summary, cells):
    with (root/"shock_segments.csv").open() as f:
        return list(csv.DictReader(f))


ax = panel(1, "02   合并后经节点 2 传入两条子支", "时间 (ms)", "沿管坐标 (mm)")
segments = simulate("merge-split", audit=tracks)
for i, label, color in [(1,"后波",blue), (2,"前波",red), (3,"合并波",ink), (4,"大支",teal), (5,"小支",red)]:
    seq = [r for r in segments if int(r["id"]) == i]
    x = [float(seq[0]["t0"])] + [float(r["t1"]) for r in seq]
    y = [float(seq[0]["x0"])] + [float(r["x1"]) for r in seq]
    ax.plot([t*1e3 for t in x], [v*1e3 for v in y], "--" if i == 5 else "-",
            lw=2 if i != 4 else 3.5, color=color, label=label)
    if i == 3:
        ax.axvline(x[-1]*1e3, color=muted, lw=1, ls=":")
        ax.text(x[-1]*1e3+1.6, 122, "分叉点\n子支从 0 计", color=muted)
ax.legend(loc="upper left", fontsize=9, ncol=2, columnspacing=.9)
ax.set_ylim(-5, 200)

ax = panel(2, "03   分叉损失系数与三维 CFD 对照", "CFD 提取的 K", "模型预测的 K")
with (here/"cfd/asymmetric_fit.csv").open() as f:
    data = list(csv.DictReader(f))
limit = max(float(r[k]) for r in data for k in ("K","K_model"))*1.05
ax.plot([0,limit],[0,limit], ls=":", color=muted)
for group, name, marker, color in [("train","拟合","o",blue),("test","留出几何","s",teal),("mesh","网格加密","^",red)]:
    values = [r for r in data if r["group"] == group]
    err = sum(float(r["error"]) for r in values)/len(values)
    ax.scatter([float(r["K"]) for r in values], [float(r["K_model"]) for r in values],
               marker=marker, s=38, color=color, alpha=.86, edgecolors="white", lw=.55,
               label=f"{name}   {err:.2%}")
ax.set(xlim=(0,limit), ylim=(0,limit))
ax.legend(title="平均绝对百分比误差", fontsize=9, title_fontsize=9)

ax = panel(3, "04   瓣膜时刻对照 4096 个宏步的参考解", "激活时段细分数（实际接受子步数）", "最大时刻偏差 (ns)")
events = [l.split()[-3:] for l in lines if l.startswith("valves resolution")]
err = [float(r[2])*1e9 for r in events]
ax.bar(range(3), err, width=.54, color=[muted,blue,teal])
ax.set_yscale("log")
ax.set_ylim(1,1e5)
ax.set_xticks(range(3), [f"{n if n != '0' else '关闭'}  ({steps})" for n,steps,_ in events])
for i, e in enumerate(err):
    ax.text(i, e*1.3, f"{e:,.2f}", ha="center", weight="bold")
fig.savefig(sys.argv[2] if len(sys.argv)>2 else here/"extended.png", dpi=160)
