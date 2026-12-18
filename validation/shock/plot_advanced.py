"""Usage: python -B validation/shock/plot_advanced.py EXE OUTPUT.png"""
import sys
from pathlib import Path
import math

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager, pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'tests'))
from shock_advanced import run, fixture, friction_reference
from shock_reference import reference

font = next((s for s in ('Microsoft YaHei','Noto Sans CJK SC','SimHei')
             if s in font_manager.get_font_names()), 'sans-serif')
ink, teal, orange, blue = '#192f44','#007f83','#ce512c','#365aa4'
mpl.rcParams.update({'font.family': font, 'font.size': 10, 'axes.unicode_minus': False,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor':'#becfd7',
                     'axes.labelcolor':ink,'text.color':ink, 'xtick.color': ink,'ytick.color':ink})
fig, axes = plt.subplots(2, 2, figsize=(12,8))
fig.subplots_adjust(left=.085, right=.97, bottom=.09, top=.84, hspace=.51, wspace=.24)
fig.text(.035,.936,'一维血流   /   从管内激波到末端负载',fontsize=19,weight='bold')
fig.text(.035,.89,'同一命令行求解器运行四组独立算例。空心点为单元平均值，虚线标示解析位置或到达时刻。',color='#48647a')

def panel(i, title, x, y):
    ax = axes.flat[i]
    ax.set_title(title, loc='left', pad=11, weight='bold', fontsize=12)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.grid(axis='y',color='#e6ecf0')
    ax.set_axisbelow(True)
    ax.tick_params(length=3)
    return ax

def sample(name):
    return run(name, fixture(name))

ax = panel(0,'01   熵限制与保正   /   面积比 10∶1，40 ms','位置（mm）','截面积（mm²）')
_, _, y, _ = sample('entropy')
x = [1000*r['x'] for r in y]
ax.step(x, 1e6*reference('A2',len(x))[:,0], where='mid',color=ink,label='自相似参考解')
ax.plot(x,[r['A']*1e6 for r in y],'o',ms=3.4,mfc='white',color=teal,label='WENO5 + 熵限制')
ax.legend(frameon=False)
ax = panel(1,'02   锥管与材料跳变   /   有摩擦恒流','位置（mm）','总压（Pa）')
_, _, y, _ = sample('friction')
x = [1000*r['x'] for r in y]
ax.plot(x,list(friction_reference(len(x),1.e-5)),color=ink,label='独立 RK4 积分')
ax.plot(x,[r['P']+525*(r['Q']/r['A'])**2 for r in y],'o',ms=3.2,mfc='white',color=orange,label='数值稳态')
ax.axvline(100,ls=':',lw=1,color='#8898a0')
ax.legend(frameon=False)
ax = panel(2,'03   激波通过分叉   /   分流比 60∶40，40 ms','距分叉的距离（mm）','截面积（mm²）')
_, _, y, _ = sample('crossing')
for k, color, label in ((1, teal, '大支管'),(2, blue,'小支管')):
    group = [r for r in y if r['vessel']==k]
    ax.plot([1000*r['x'] for r in group],[1e6*r['A'] for r in group],'-o',lw=1.3,ms=4,mfc='white',color=color,label=label)
ax.axvline(1000*(.04*4*math.sqrt(3.5)/3-.05),ls='--',color=ink,lw=1.2,label='解析波前')
ax.set_xlim(35,65)
ax.legend(frameon=False)
ax = panel(3,'04   激波到达隐式 WK3   /   时间常数 1 μs','时间（ms）','压力（Pa）')
_, _, _, w = sample('stiff-wk')
for field, color, label in [('p',orange,'管端压力'),('pc',blue,'电容压力')]:
    ax.plot([r['time']*1000 for r in w],[r[field] for r in w],color=color,label=label)
ax.axvline(60/1.4568562467,ls='--',lw=1.2,color=ink,label='解析到达时间')
ax.set_xlim(32,60)
ax.legend(frameon=False,loc='center right')
fig.savefig(sys.argv[2],dpi=126)
