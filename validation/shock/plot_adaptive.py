"""Rebuild the figure from CLI output and the grid replay, without a GPU."""
from ast import literal_eval
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager, pyplot as plt

here = Path(__file__).resolve().parent
lines = (here/'adaptive-checks.txt').read_text(encoding='utf8').splitlines()
ink, blue, teal, rust, muted = '#142e43','#3f5eae','#007d73','#b84824','#536b7a'
font = next((s for s in ('Microsoft YaHei','Noto Sans CJK SC','SimHei')
             if s in font_manager.get_font_names()), 'sans-serif')
mpl.rcParams.update({'font.family':font,'font.size':10,'axes.unicode_minus':False,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b6cad0',
                     'axes.labelcolor':ink,'text.color':ink,'xtick.color':muted,'ytick.color':muted,
                     'legend.frameon':False})
fig, ((a,b),(c,d)) = plt.subplots(2,2,figsize=(13,8.4))
fig.subplots_adjust(left=.082,right=.974,top=.811,bottom=.09,hspace=.55,wspace=.25)
fig.text(.048,.925,'血管网络数值验证',fontsize=22,weight='bold')
fig.text(.048,.88,'局部自适应有限体积    /    变速激波    /    三维分叉损失    /    全隐式 0D–1D 闭环',color=muted,fontsize=12)


def line(key):
    return next(v for v in lines if v.startswith(key+' '))


def rate(key):
    return literal_eval(line(key).split('orders ')[1])[-1]


for ax,title in zip((a,b,c,d),('A    含摩擦渐缩网络的光滑波','B    变速双激波的合并时刻',
                               'C    通过双支检验的网格收敛指数','D    含瓣膜切换的全网末段自收敛阶')):
    ax.set_title(title,loc='left',pad=14,fontsize=13,weight='bold')
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e4ecef')
for key,color,name in [('dA',teal,'面积扰动'),('Q',blue,'流量')]:
    err = literal_eval(line('adaptive '+key).split('errors ')[1].split(' orders')[0])
    a.semilogy(range(3),err,'o-',lw=2,label=f'{name}    {rate("adaptive "+key):.2f} 阶',color=color)
a.set_xticks(range(3),['100 / 200','200 / 400','400 / 800'])
a.set(xlabel='相邻两级的每管单元数',ylabel='相对 L1 差')
a.legend()
merge = [list(map(float,r.split()[-3:])) for r in lines if r.startswith('merge raw/')]
for j,label,color in [(0,'原始检测',rust),(1,'变速拟合',teal)]:
    b.semilogy(range(4),[r[j]*1.e6 for r in merge],'o-',color=color,label=label,lw=2)
b.set_xticks(range(4),['240','480','960','1920'])
b.set(xlabel='每管单元数，参考网格为 3840',ylabel='绝对时差 (μs)')
b.legend()
with (here/'cfd/high_re_fit.csv').open() as f:
    pairs = sorted({(r['geometry'],r['target']) for r in csv.DictReader(f) if r['paired']=='1'})
with (here/'cfd/high_re_gci.csv').open() as f:
    gci = {(r['geometry'],r['target'],r['branch']):float(r['GCI'])*100
           for r in csv.DictReader(f) if r['study']=='matched' and r['status']=='pass'}
for j,label,color in [(1,'第一支',blue),(2,'第二支',teal)]:
    bars = c.bar([i+.18*(2*j-3) for i in range(len(pairs))],
                 [gci[g,r,str(j)] for g,r in pairs],.33,color=color,label=label)
    c.bar_label(bars,fmt='%.2f',padding=2,fontsize=9)
c.set_xticks(range(len(pairs)),[f'G{g}\nRe {r}' for g,r in pairs])
c.axhline(5,ls='--',color=rust,lw=1.1)
c.set(ylim=(0,6.8),ylabel='细网格 GCI (%)',xlabel='红色虚线为 5% 上限')
c.legend(loc='upper right',ncol=2)
for j,key,label,color in [(0,'space+time','相容初值，1 次切换',teal),(1,'four valves','四瓣膜，8 次切换',rust)]:
    v = [rate(key+' '+k) for k in (('dA','Q','ports','volumes','event') if not j else ('A','Q','ports','volumes','events'))]
    bars = d.bar([i+.18*(2*j-1) for i in range(5)],v,.33,color=color,label=label)
    d.bar_label(bars,fmt='%.2f',padding=2,fontsize=9)
d.set_xticks(range(5),['面积','流量','端口输运','腔室容积','切换时刻'])
d.set(ylim=(0,6.3),ylabel='实测阶',xlabel='空间和宏步同步加密')
d.legend(loc='upper right',ncol=2,fontsize=9)
fig.savefig(here/'adaptive.png',dpi=165)
