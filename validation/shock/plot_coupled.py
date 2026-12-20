"""Usage: python -B plot_coupled.py EXE OUTPUT.png. Re-run the plotted tests."""
from pathlib import Path
import math
import sys
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import ScalarFormatter

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'tests'))
from shock_coupled import calibrate, fixture, rows, simulate, smooth

ink, teal, red, blue, muted = '#15344c', '#00796b', '#c45232', '#3e60a2', '#547082'
font = next((s for s in ('Microsoft YaHei', 'Noto Sans CJK SC', 'SimHei')
             if s in font_manager.get_font_names()), 'sans-serif')
mpl.rcParams.update({'font.family': font, 'font.size': 10, 'axes.unicode_minus': False,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#b8c8d0',
                     'text.color': ink, 'axes.labelcolor': ink, 'xtick.color': muted, 'ytick.color': muted,
                     'legend.frameon': False})
fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.7))
fig.subplots_adjust(left=.082, right=.96, bottom=.092, top=.815, hspace=.55, wspace=.28)
fig.text(.043, .923, '一维血流   /   四项算法验证', fontsize=20, weight='bold')
fig.text(.043, .874, '光滑波与运动激波采用解析解对照    ·    三维标定采用刚性对称 Y 管    ·    瓣膜切换采用合成短脉冲', color=muted)


def panel(i, title, x, y):
    ax = axes.flat[i]
    ax.set_title(title, loc='left', pad=13, weight='bold', fontsize=12)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.grid(True, alpha=.42, color='#c6d6df')
    ax.set_axisbelow(True)
    return ax


def load(name, log, text=None):
    return simulate(name, text, lambda root, *_: list(rows(root, log)))


ax = panel(0, '01    光滑区的面积误差', '单元数', '归一化 L1 误差')
for mode, tag, color in [('patch', '原逐单元限制', blue), ('smooth', '光滑修正与 ADER3', teal)]:
    err = smooth('hybrid_weno5', cell='cell_entropy_'+mode)
    ax.loglog([50, 100, 200, 400], err, 'o-', color=color, lw=2,
              label=tag+f'   {math.log2(err[-2]/err[-1]):.2f} 阶')
ax.set_xticks([50, 100, 200, 400])
ax.get_xaxis().set_major_formatter(ScalarFormatter())
ax.set_xticks([], minor=True)
ax.legend(loc='lower left', fontsize=9)

ax = panel(1, '02    右行激波的亚单元定位误差', '时间 (ms)', '数值位置减解析位置 (μm)')
for n, color in zip((120, 240, 480), (red, blue, teal)):
    text = fixture('traveling').replace('M: 240', f'M: {n}').replace('from: 60', f'from: {n//4}')
    data = load('traveling', 'shock_path', text)
    ax.plot([r['time']*1000 for r in data], [(r['x_m']-.06-r['time']*4*math.sqrt(3.5)/3)*1.e6
            for r in data], color=color, lw=1.45, label=f'{n} 单元')
ax.legend(fontsize=9, ncol=3, loc='upper right')
ax.set_xlim(0, 30)
ax.margins(y=.18)

ax = panel(2, '03    分叉核心区的总压损失系数', '三维 CFD 推算值', '模型预测值')
data = list(calibrate.extract(calibrate.HERE/'sections.csv'))
calibrate.fit(data)
ax.plot([7, 75], [7, 75], '--', color=muted, lw=1)
for key, name, color, mark in [('train', '拟合', muted, 'o'), ('test', '留出角度', teal, 's'),
                               ('mesh', '加密网格', red, '^')]:
    group = [r for r in data if r['group'] == key]
    ax.scatter([r['K'] for r in group], [r['prediction'] for r in group], color=color,
               s=34, marker=mark, label=name, alpha=.85, edgecolor='white', linewidth=.6)
ax.set_xlim(7, 75)
ax.set_ylim(7, 75)
ax.legend(loc='upper left', fontsize=9)

ax = panel(3, '04    一个 12 ms 时间步内的六次切换', '时间 (ms)', '阀门开放时段')
events = load('multi-switch', 'shock_events')
for y, key in enumerate([(0, 6), (0, 3), (1, 0)]):
    e = [r for r in events if (r['is_port'], r['index']) == key]
    x, z = (r['t_root']*1000 for r in e)
    for l, r in ([(x, z)] if e[0]['opens'] else [(0, x), (z, 12)]):
        ax.barh(y, r-l, left=l, height=.27, color=(blue, teal, red)[y])
    for t in (x, z):
        ax.text(t, y+.22, f'{t:.3f}', ha='center', fontsize=9)
ax.set_xlim(0, 12)
ax.set_ylim(-.56, 2.63)
ax.set_yticks([0, 1, 2], ['二尖瓣', '肺动脉瓣', '主动脉瓣'])
ax.grid(axis='y', visible=False)
fig.savefig(sys.argv[2], dpi=155, facecolor='white')
