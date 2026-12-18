"""Regenerate four verification panels from the CLI. Run plot_local.py EXE OUTPUT.png"""
from pathlib import Path
import sys
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import font_manager, pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'tests'))
from shock_local import simulate, fixture, rows, tail_pressure

ink, teal, red, blue = '#193549', '#00796e', '#ba4428', '#3859a0'
font = next((s for s in ('Microsoft YaHei', 'Noto Sans CJK SC', 'SimHei')
             if s in font_manager.get_font_names()), 'sans-serif')
mpl.rcParams.update({'font.family': font, 'font.size': 10, 'axes.unicode_minus': False,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#becfd7',
                     'text.color': ink, 'axes.labelcolor': ink, 'xtick.color': ink, 'ytick.color': ink})
fig, axes = plt.subplots(2, 2, figsize=(12, 8.4))
fig.subplots_adjust(left=.085, right=.962, bottom=.083, top=.842, hspace=.52, wspace=.25)
fig.text(.032, .934, '一维血流   /   逐单元熵限制与闭环耦合验证', fontsize=19, weight='bold')
fig.text(.032, .89, '四组独立算例。曲线由命令行程序重算，闭环压力取自合成模型的两个连续心动周期。', color='#46677a')


def panel(i, title, x, y):
    ax = axes.flat[i]
    ax.set_title(title, loc='left', pad=11, weight='bold', fontsize=12)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.set_axisbelow(True)
    ax.grid(axis='y', color='#e1eaef')
    ax.tick_params(length=3)
    return ax


def column(name):
    return lambda root, s, y: list(rows(root, 'shock_'+name))


ax = panel(0, '01   J3 左激波   /   波后平台局部放大', '轴向位置（mm）', '相对跃幅的偏差（%）')
base = fixture('J3-cell').replace('cellLedger: true, ', '')
star = .00018074580009349496
ax.axhline(0, lw=1, ls='--', color=ink)
for text, label, color in [(base.replace('cell_entropy', 'network_entropy').replace('hybrid_weno5', 'weno5'),
                            '全网限制', red), (base, '逐单元限制', teal)]:
    _, y = simulate('J3-cell', text)
    data = [r for r in y if .021 < r['x'] < .031]
    z = [100*(r['A']-star)/(star-.000099) for r in data]
    ax.plot([1000*r['x'] for r in data], z, 'o-', ms=4, color=color, label=f'{label}   {max(z):.3g}%')
ax.set_ylim(-1.8, 2.2)
ax.set_xlim(21.5, 30.5)
ax.legend(frameon=False, loc='lower right')

ax = panel(1, '02   驻定激波   /   下游边界决定位置', '下游总压（Pa）', '激波位置（mm）')
x = [i/1000 for i in range(66, 157, 9)]
heads = [tail_pressure(z) for z in x]
loc = [simulate('auto-jump', fixture('auto-jump').replace('709.6270026722553', str(h)),
                column('locations'))[0] for h in heads]
ax.plot(heads, [1000*z for z in x], lw=1.5, color=ink, label='独立积分')
ax.scatter(heads, [1000*r['root_m'] for r in loc], s=35, facecolors='white', edgecolors=red,
           linewidth=1.5, label='搜索结果', zorder=3)
ax.legend(frameon=False)

ax = panel(2, '03   分叉激波   /   由几何计算局部损失', '时间（ms）', '累计损失（mJ）')
nodes = simulate('geometry', audit=column('nodes'))
for vessel, color in [(2, teal), (3, blue)]:
    data = [r for r in nodes if r['vessel'] == vessel]
    total = 0.
    work, t = [], []
    for r in data:
        total += r['weight']*r['loss_power']
        if r['stage'] == 1:
            t.append(1000*r['time'])
            work.append(1000*total)
    ax.plot(t, work, lw=2, color=color, label=f"{data[-1]['angle_deg']:.0f}°   K = {data[-1]['K']:.5f}")
ax.legend(frameon=False)

ax = panel(3, '04   闭环耦合   /   双端口与四心腔', '时间（s）', '阶段压力（kPa）')
data = simulate('closed-heart', audit=column('loop'))[1::4]
for key, label, color in [('P_LV', '左室', teal), ('P_SA', '体动脉', red), ('P_RV', '右室', blue)]:
    ax.plot([r['stage_time'] for r in data], [r[key]/1000 for r in data], color=color, label=label, lw=1.8)
ax.set_xlim(0, 1.6)
ax.set_ylim(bottom=0)
ax.legend(frameon=False, loc='upper right')
fig.savefig(sys.argv[2], dpi=160)
