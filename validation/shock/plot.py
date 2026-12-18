"""Plot area profiles and grid errors. Run with Python, pandas and matplotlib."""
import matplotlib as mpl
mpl.use('Agg')
from pathlib import Path
from matplotlib import pyplot as plt
import pandas as pd
import numpy as np
from matplotlib import font_manager
import sys
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
df,exact,met=[pd.read_csv(root/('bench_'+x+'.csv')) for x in ['cells','exact','metrics']]
font=next((f for f in ('Microsoft YaHei','Noto Sans CJK SC','SimHei') if f in font_manager.get_font_names()),'sans-serif')
mpl.rcParams.update({'font.family':font,'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bfd0db','axes.unicode_minus':False,'axes.labelcolor':'#405363','xtick.color':'#405363','ytick.color':'#405363','text.color':'#162c40','lines.linewidth':1.6})
fig,axes=plt.subplots(2,3,figsize=(13.6,7.6))
fig.subplots_adjust(top=.795,left=.075,right=.977,bottom=.125,wspace=.30,hspace=.39)
fig.text(.03,.935,'一维血流激波捕捉   /   波前位置与网格误差',fontsize=18,fontweight='bold')
choices=[('godunov2','Godunov + 特征限幅','#187f93','o'),('ghr','GHR-HLL','#aa6e09','s'),('dot','DOT','#8253ac','^'),('ader3','Godunov + WENO5 + ADER3','#df493d','D')]
for col,(case,length,title,zoom) in enumerate([('A2',.5,'动脉强激波  ·  40 ms',(.44,.492)),('J2',.2,'动脉双激波  ·  7 ms',(.166,.193)),('J3',.2,'静脉左行激波  ·  25 ms',(.007,.034))]):
    ax,bottom=axes[:,col]
    ax.set_title(case+'    '+title,loc='left',fontweight='bold',fontsize=12,pad=10)
    z=exact.query('case==@case and N==200')
    ax.step((z.j+.5)*length*1000/200,z.A*1e6,where='mid',color='#162c40',label='参考单元平均值',lw=1.95)
    for m,label,color,marker in choices:
        d=df.query('case==@case and method==@m and N==200')
        ax.plot((d.j+.5)*length*1000/200,d.A*1e6,label=label,color=color,marker=marker,markersize=3.9,markerfacecolor='white',markeredgewidth=.9,lw=1.2)
        x=met.query('case==@case and method==@m').sort_values('N')
        bottom.plot(x.N,100*x.A_rel_L1,label=label,color=color,marker=marker,markersize=5,markerfacecolor='white')
    ax.set_xlim(*[x*1000 for x in zoom])
    ax.set_ylim(*[(65,385),(327,340),(90,190)][col])
    ax.set_xlabel('波前局部位置 x（mm）')
    bottom.set_xscale('log',base=2)
    bottom.set_xticks([100,200,400],['100','200','400'])
    bottom.set_xlabel('比较区间网格数')
    bottom.set_ylim(bottom=0)
    for a in (ax,bottom):
        a.grid(True,axis='y',color='#e3ecf1',lw=.8)
        a.tick_params(length=3)
        a.set_axisbelow(True)
axes[0,0].set_ylabel('截面积（mm²）')
axes[1,0].set_ylabel('面积相对 L1 误差（%）')
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.024,.912),ncol=5,frameon=False)
fig.text(.03,.026,'上排为 200 格时的激波局部剖面，下排误差按整个比较区间计算。CFL = 0.4。J3 仅比较前 0.20 m，计算域向右延伸 0.10 m。',color='#405363',fontsize=10)
fig.savefig(root/'shock-results.png',dpi=144)
