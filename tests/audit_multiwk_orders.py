"""Independently verify exported two-port parameters and plot the benchmark."""
import json
from pathlib import Path
import sys
import numpy as np
import yaml


def check_single(root, fits):
    curves={}
    reference=None
    for n in (4,8,12,16):
        b=yaml.safe_load((root/f'wk{n}.yaml').read_text())['microcirculation']['beds'][0]
        assert len(b['sections'])==n and 'vein' not in b and b['Rp']>0
        f,train,re,im,rfit,ifit=np.loadtxt(root/f'wk{n}.bed0.csv',delimiter=',',skiprows=1).T
        s=2j*np.pi*f
        target=re+1j*im
        if reference is not None:
            np.testing.assert_array_equal(reference,target)
        reference=target
        z=np.full(len(f),b['Rp'],complex)
        dc=b['Rp']
        for t in b['sections']:
            r,c,i=t['R'],t['C'],t['I']
            assert min(r,c,i)>0
            dc+=r
            z+=1/(s*c+1/(r+s*i))
        stats=fits[str(n)]
        np.testing.assert_allclose(dc,stats['Rdc'],rtol=1e-12)
        np.testing.assert_allclose(z,rfit+1j*ifit,rtol=1e-10)
        hold=train==0
        assert hold.sum()==750
        rel=np.linalg.norm((z-target)[hold])/np.linalg.norm(target[hold])
        np.testing.assert_allclose(rel,stats['holdout'],rtol=1e-10)
        curves[n]=100*np.abs(z/target-1)
        np.testing.assert_allclose(curves[n].max()/100,stats['maxPoint'],rtol=1e-10)
        print(n,'holdout %',100*rel)
    return f,curves


def check(root):
    fits=json.loads((root/'fits.json').read_text())['metrics']
    errors=json.loads((root/'errors3.json').read_text())
    rows=json.loads((root/'timings.json').read_text())
    if 'transfer' not in fits['4']:
        f,curves=check_single(root,fits)
        return f,curves,errors,rows
    curves={}
    reference=None
    for n in (4,8,12,16):
        b=yaml.safe_load((root/f'wk{n}.yaml').read_text())['microcirculation']['beds'][0]
        a=np.loadtxt(root/f'wk{n}.bed0.csv',delimiter=',',skiprows=1)
        f=a[:,0]
        s=2j*np.pi*f
        target=a[:,2::4]+1j*a[:,3::4]
        if reference is not None:
            np.testing.assert_array_equal(reference,target)
        reference=target
        assert len(b['sections'])==n and b['Ctotal']>0 and min(b['Rp'],b['Rv'])>0
        z=np.ones((len(s),2,2),complex)/(s[:,None,None]*b['Ctotal'])
        dc=np.diag([b['Rp'],b['Rv']])
        z+=dc
        for branch in b['sections']:
            r,c,i=(branch[k] for k in ('R','C','I'))
            assert min(r,c,i)>0
            w=np.array([branch['wa'],branch['wv']])
            ww=np.outer(w,w)
            if branch.get('parallel'):
                adm=s*c+1/r+1/(s*i)
            else:
                adm=s*c+1/(r+s*i)
                dc+=ww*r
            z+=ww/adm[:,None,None]
        e=np.array([1.,-1.])
        stats=fits[str(n)]
        np.testing.assert_allclose(e@dc@e,stats['Rdc'],rtol=1e-12)
        y=np.linalg.inv(z)
        assert np.linalg.eigvalsh(y.real).min()>0
        pred=y[:,[0,0,1],[0,1,1]]
        np.testing.assert_allclose(pred,a[:,4::4]+1j*a[:,5::4],atol=1e-21,rtol=1e-10)
        diff=(pred-target)*[1,np.sqrt(2),1]
        ref=target*[1,np.sqrt(2),1]
        hold=a[:,1]==0
        assert hold.sum()==750
        rel=np.linalg.norm(diff[hold])/np.linalg.norm(ref[hold])
        np.testing.assert_allclose(rel,stats['holdout'],rtol=1e-10)
        curves[n]=100*np.linalg.norm(diff,axis=1)/np.linalg.norm(ref,axis=1)
        np.testing.assert_allclose(curves[n].max()/100,stats['maxPoint'],rtol=1e-10)
        for cycles in (1,3):
            trace=np.loadtxt(root/f'trace{n}_{cycles}.csv',delimiter=',',skiprows=1)
            vol=trace[:,1]+.0004*np.cumsum(trace[:,6]+trace[:,8])
            assert np.ptp(vol)<1e-16
        print(n,'holdout %',100*rel)
    return f,curves,errors,rows


def plot(root):
    import matplotlib.pyplot as plt
    f,curves,errors,rows=check(root)
    paired="Pv" in errors["4"]["all"]
    fig,ax=plt.subplots(2,2,figsize=(12,7.3),layout='constrained')
    colors=['#ac4728','#ce8117','#007877','#395494']
    for (n,c),color in zip(curves.items(),colors):
        ax[0,0].semilogy(f,c,color=color,label=str(n),lw=1.5)
    ax[0,0].set(xlabel='Frequency (Hz)',ylabel='Relative error (%)',title='Two-port admittance matrix' if paired else 'One-port impedance')
    ax[0,0].legend(ncol=4,frameon=False)
    for k,label in enumerate(('Pressure (Pa)','Flow (mL/s)')):
        p=ax[1,k]
        for key,side,mark,color in [('a','Artery','o','#ac4728'),('v','Vein','s','#395494')]:
            if key=='v' and not paired:
                continue
            for cycle,ls in [(1,'-'),(3,'--')]:
                val=[errors[str(n)][f'cycle{cycle}']['PQ'[k]+key]['rms'] for n in curves]
                p.semilogy(list(curves),val,ls,marker=mark,color=color,label=f'{side}, cycle {cycle}')
        p.set(xticks=list(curves),xlabel='Storage sections',ylabel=label,title='Coupled RMS error')
        p.legend(fontsize=8,ncol=2,frameon=False)
    p=ax[0,1]
    for x,n in enumerate([0,*curves]):
        r=[a for a in rows if a['cycles']==3 and a['order']==n]
        t=np.array([a['total'] for a in r])
        p.bar(x,np.median(t),color='#414856' if n==0 else colors[x-1])
        p.vlines(x,min(t),max(t),color='k')
        p.text(x,max(t)+.05,f'{np.median(t):.3f}',ha='center')
    p.set(xticks=range(5),xticklabels=['Tree','4','8','12','16'],ylabel='Seconds',
          title='3 cycles, setup + stepping (median and range)')
    p.set_ylim(top=p.get_ylim()[1]*1.13)
    for p in ax.flat:
        p.spines[['top','right']].set_visible(False)
        p.grid(axis='y',alpha=.22)
        p.set_axisbelow(True)
    fig.savefig(root/'comparison.png',dpi=155)


if __name__=='__main__':
    plot(Path(sys.argv[1]))
