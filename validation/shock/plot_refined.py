"""Regenerate the subcell, shock, junction and event diagnostics. Usage: plot_refined.py EXE OUTPUT.png"""
import csv
from pathlib import Path
import sys
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import font_manager, pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'tests'))
from shock_refined import simulate, fixture, rows

ink, teal, red, blue = '#173745', '#00746c', '#b74628', '#3958a1'
font = next((s for s in ('Microsoft YaHei', 'Noto Sans CJK SC', 'SimHei')
             if s in font_manager.get_font_names()), 'sans-serif')
mpl.rcParams.update({'font.family': font, 'font.size': 10, 'axes.unicode_minus': False,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#b8c8d0',
                     'text.color': ink, 'axes.labelcolor': ink, 'xtick.color': ink, 'ytick.color': ink})
fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.6))
fig.subplots_adjust(left=.09, right=.956, bottom=.089, top=.832, hspace=.51, wspace=.29)
fig.text(.036, .933, '一维血流   /   激波、分叉与瓣膜切换', fontsize=19, weight='bold')
fig.text(.036, .887, '单管基准与三个独立验证算例    ·    过冲按面积跃幅归一化    ·    闭环采用合成参数', color='#46677a')


def panel(i, title, x, y):
    ax = axes.flat[i]
    ax.set_title(title, loc='left', pad=11, weight='bold', fontsize=12)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.set_axisbelow(True)
    ax.grid(axis='y', color='#e1eaef')
    ax.tick_params(length=3)
    return ax


ax = panel(0, '01   J3 左激波   /   两档网格的过冲', '前 0.2 m 的网格数', '局部过冲（%）')
with Path(__file__).with_name('bench_metrics.csv').open(encoding='utf8') as f:
    cases = {(int(row['N']), row['method']): 100*float(row['left_overshoot']) for row in csv.DictReader(f)
             if row['case'] == 'J3'}
for method, shift, color, label in [('local', -.18, blue, '逐单元限制'), ('patch', .18, teal, '增加局部面积约束')]:
    bars = ax.bar([shift, 1+shift], [cases[n, method] for n in (200, 400)], width=.34, color=color, label=label)
    ax.bar_label(bars, fmt='%.6f', padding=4, fontsize=9)
ax.set_xticks([0, 1], ['200', '400'])
ax.set_ylim(0, max(cases[400, 'local'], cases[400, 'patch'])*1.19)
ax.legend(loc='upper left', frameon=False)

ax = panel(1, '02   驻定激波   /   单元内的体积积分', '轴向位置（mm）', '单元平均面积（mm²）')
base = fixture('jump-subcell')
for method, color, label in [('auto', blue, '取最近网格面'), ('subcell', teal, '分段积分')]:
    _, y = simulate('jump-subcell', base.replace('jumpAt: subcell', 'jumpAt: '+method))
    ax.step([c['x']*1000 for c in y], [c['A']*1.e6 for c in y], where='mid', color=color, lw=2,
            ls='--' if method == 'auto' else '-', label=label)
ax.set_xlim(135, 151)
ax.set_ylim(50, 181)
ax.axvspan(142, 144, color=teal, alpha=.08)
ax.axvline(143, color=red, lw=1.3, ls=':', label='参考位置 143 mm')
ax.legend(loc='center left', frameon=False, fontsize=9)

ax = panel(2, '03   分叉激波   /   界面速度决定损失系数', '时间（ms）', '局部损失系数 K')
nodes = simulate('flow-split', audit=lambda root, s, y: list(rows(root, 'shock_nodes')))
for k, color in [(2, teal), (3, blue)]:
    group = [r for r in nodes if r['stage'] == 1 and r['vessel'] == k]
    ax.plot([r['time']*1000 for r in group], [r['K'] for r in group],
            lw=1.8, color=color, label=f"{group[0]['angle_deg']:.0f}° 子支")
ax.set_xlim(19, 25)
ax.set_ylim(bottom=0)
ax.legend(frameon=False)

ax = panel(3, '04   四瓣膜开闭   /   两个连续心动周期', '时间（s）', '打开时段')
events = simulate('valve-events', audit=lambda root, s, y: list(rows(root, 'shock_events')))
labels = ['二尖瓣', '主动脉瓣', '三尖瓣', '肺动脉瓣']
for i, key in enumerate([(0, 6), (1, 0), (0, 2), (0, 3)]):
    group = [r for r in events if (r['is_port'],r['index']) == key]
    begin = None if group[0]['opens'] else 0.
    for e in group + [dict(opens=False, t_root=1.6)]:
        if e['opens']:
            begin = e['t_root']
        elif begin is not None:
            ax.barh(i, e['t_root']-begin, height=.45, left=begin, color=teal if i < 2 else blue)
            begin = None
ax.axvline(.8, color='#a2b6c0', lw=1, ls='--')
ax.set_yticks(range(4), labels)
ax.set_xlim(0, 1.6)
ax.set_ylim(3.55, -.55)
ax.set_ylabel('')
fig.savefig(sys.argv[2], dpi=150)
