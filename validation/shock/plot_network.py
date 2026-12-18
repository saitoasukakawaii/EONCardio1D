"""Run the solver and plot the four network tests. Usage: plot_network.py EXE OUTPUT.png"""
from pathlib import Path
import math
import sys
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager, pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'tests'))
from shock_network import run, fixture

ink, teal, red, blue='#183347','#007973','#c0482a','#3659a1'
font=next((s for s in ('Microsoft YaHei','Noto Sans CJK SC','SimHei')
           if s in font_manager.get_font_names()),'sans-serif')
mpl.rcParams.update({'font.family':font,'font.size':10,'axes.unicode_minus':False,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#becfd7',
                     'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink})
fig,axes=plt.subplots(2,2,figsize=(12,8.4))
fig.subplots_adjust(left=.083,right=.964,bottom=.088,top=.842,hspace=.51,wspace=.244)
fig.text(.032,.935,'一维血流   /   非均质网络与跨临界流动',fontsize=19,weight='bold')
fig.text(.032,.889,'四项独立试验。图中曲线由命令行程序直接生成，二阶参照线用于比较时间步减半时的误差衰减。',color='#46677a')

def panel(i,title,x,y):
    ax=axes.flat[i]
    ax.set_title(title,loc='left',pad=11,weight='bold',fontsize=12)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e1eaef')
    ax.tick_params(length=3)
    return ax

ax=panel(0,'01   非均质网络   /   压力波传过分叉，85 ms','距节点的有向距离（mm）','压力（Pa）')
_,_,y,_,_=run('network-entropy')
for i,c,label in [(0,ink,'母管'),(1,teal,'锥形支管'),(2,red,'等径支管')]:
    rows=[r for r in y if r['vessel']==i]
    ax.plot([1000*r['x']-(100 if i==0 else 0) for r in rows],[r['P'] for r in rows],
            color=c,label=label,lw=2)
ax.axvline(-40,ls=':',color='#9cadb9')
ax.axvline(0,ls='--',color='#9cadb9')
ax.legend(frameon=False,loc='upper right')
ax=panel(1,'02   含摩擦稳态   /   两种跨临界路径','轴向位置（mm）','速度与波速之比 |u|/c')
for name,label,c in [('sonic','连续跨声速',teal),('jump','驻定激波',red)]:
    _,_,y,_,_=run(name)
    ax.plot([1000*r['x'] for r in y],[abs(r['Q']/r['A'])/r['c'] for r in y],color=c,label=label,lw=2)
ax.axhline(1,ls='--',color=ink,lw=1)
ax.set_ylim(.25,2.52)
ax.legend(frameon=False,ncol=2,loc='upper center')
ax=panel(2,'03   分叉耗散   /   激波从母管到达节点','时间（ms）','累计局部损失（mJ）')
for factor,c in [(1,red),(.5,blue),(0,teal)]:
    text=fixture('lossy')
    for key,value in [('distal',.02),('proximal',.002),('proximal',.003)]:
        text=text.replace(f'loss_{key}: {value}',f'loss_{key}: {value*factor}')
    _,_,_,rows,_=run('lossy',text)
    t,work=[],[]
    total=0.
    for r in rows:
        total+=r['weight']*r['loss_power']
        if r['stage']==1 and r['vessel']==3:
            t.append(r['time']*1.e3)
            work.append(total*1.e3)
    ax.plot(t,work,label=f'损失系数 × {factor}',color=c,lw=2)
ax.legend(frameon=False)
ax=panel(3,'04   隐式 WK3   /   固定空间网格，时间收敛','每周期时间步数','终时绝对误差（Pa）')
values=[]
steps=[24,48,96,192,384]
for n in steps+[1536]:
    _,_,y,_,w=run('sdirk-order',fixture('sdirk-order').replace('nsteps: 48',f'nsteps: {n}'))
    values.append((w[-1]['pc'],[r['P'] for r in y]))
pc,p=values.pop()
a=[abs(x-pc) for x,_ in values]
b=[sum(abs(x-y) for x,y in zip(p,z))/len(p) for _,z in values]
ax.loglog(steps,[2*a[0]*(24/n)**2 for n in steps],ls='--',lw=1.4,color=ink,label='二阶参照')
ax.loglog(steps,a,'o-',ms=8,mfc='white',color=teal,label='电容压力')
ax.loglog(steps,b,'s:',ms=3,color=red,label='管内平均绝对误差')
ax.set_xticks(steps,[str(n) for n in steps])
ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
ax.legend(frameon=False)
fig.savefig(sys.argv[2],dpi=120)
