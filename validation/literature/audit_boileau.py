#!/usr/bin/env python3
"""Boileau Eq.10–13 errors on actual supplied samples; no fitted alignment."""
import argparse,json,pathlib,sys
import numpy as np
from prepare_boileau import Archive,table_metrics,sha,REF_ORIGIN
from boileau_ends import read_ends, signals

def read_ref(root,item):
    p=root/item['file'];raw=p.read_bytes()
    if sha(raw)!=item['sha256']:raise ValueError('reference digest mismatch')
    data=np.loadtxt(p,delimiter=',',ndmin=2)
    if len(data)!=item['samples'] or not np.isfinite(data).all():raise ValueError('reference count/finite check')
    return data

def channels(method,a,*,difference=False):
    if method.endswith('_P'):return [('P',a[:,1]*1e3)]
    if method.endswith('_Q'):return [('Q',a[:,1]*1e-6)]
    result = [('P',a[:,1]*1e3),('Q',a[:,2]*1e-6),('dR',a[:,3]*1e-3)]
    if difference:
        if a.shape[1] != 5:
            raise ValueError("expected fifth pressure difference column")
        result.append(('dP', a[:,4]*1e3))
    return result


def reference_set(b, sites, observe):
    if b in (2,3,4):
        names = ['mid'] if b < 4 else ['aorta_mid','iliac_mid']
        if b == 4 and observe:
            names.append('junction')
        methods = ('FVM','DCG','3D')
    elif b in (5,6):
        names = list(sites)
        methods = ['FVM_P','FVM_Q','DCG_P','DCG_Q']
        if b == 5:
            methods.extend(['Exp_P','Exp_Q'])
    else:
        raise ValueError("unknown native benchmark")
    return {(s,m) for s in names for m in methods}


def rms_limit(b, method, kind):
    # Pressure difference uses the authors' peak normalization (§3.8).
    # The 3D bounds follow §4.2–3. The 2% numerical cross-check is ours.
    if kind == 'dP':
        return {2:5.,3:8.}[b] if method == '3D' else 2.
    if method == '3D':
        return {2:dict(P=1.,Q=1.,dR=2.),3:dict(P=3.,Q=3.,dR=4.),
                4:dict(P=2.,Q=2.,dR=6.)}[b][kind]
    if method.startswith('Exp'):
        return dict(P=4.,Q=26.,dR=6.)[kind]
    return dict(P=1. if b<=4 else 2.,Q=2. if b<=4 else 5.,dR=6.)[kind]

def read_waveforms(root,out):
    """Verify original inputs, clocks, inventory and periodicity before measuring errors."""
    import yaml
    meta=json.loads((root/'mapping.json').read_text())
    T=meta['period'];b=meta['benchmark']
    spec=yaml.safe_load((root/'case.yaml').read_text())
    network=yaml.safe_load((root/'network.yaml').read_text())
    sites={s['name']:s for s in spec['sites']}
    if not sites or len(sites)!=len(spec['sites']) or spec['cycles']<3:
        raise ValueError('expected distinct sites and three or more complete cycles')
    observe = spec.get('observe_vessel_ends', False)
    mode = 'aorta_out' if b == 4 else 'inlet_minus_outlet'
    if (observe and (b not in (2,3,4) or meta.get('end_observations') != mode or
                     meta.get('reference_3d_time_origin_s') != REF_ORIGIN[b])) or (
            not observe and 'end_observations' in meta):
        raise ValueError("inconsistent end observation mapping")
    refs = [(i['site'], i['method']) for i in meta['references']]
    if len(set(refs)) != len(refs) or set(refs) != reference_set(b, sites, observe):
        raise ValueError("missing, repeated or unexpected author references")
    if set(meta['generated_inputs']) != {'case.yaml','network.yaml','inflow.dat'}:
        raise ValueError("incomplete input mapping")
    for f,d in meta['generated_inputs'].items():
        if sha((root/f).read_bytes())!=d:raise ValueError('input digest mismatch')
        if sha((out/f).read_bytes())!=d:raise ValueError('native input copy mismatch')
    p=out/'waveforms.csv';d=np.genfromtxt(p,delimiter=',',names=True,deletechars='');cycles=spec['cycles'];samples=spec['samples_per_cycle']
    if d.shape!=(cycles*(samples+1),) or not all(np.isfinite(d[k]).all() for k in d.dtype.names):raise ValueError('incomplete native output')
    if not np.array_equal(d['cycle'],np.repeat(np.arange(1,cycles+1),samples+1)):raise ValueError('cycle indices')
    phase=np.linspace(0,T,samples+1);grid=np.tile(phase,cycles)
    if not np.allclose(d['phase_s'],grid,atol=1e-12,rtol=0) or not np.allclose(d['t_s'],(d['cycle']-1)*T+grid,atol=1e-11,rtol=0):raise ValueError('time grid')
    # Phase T and phase zero are two records of the same accepted state.
    # A dropped or recomputed boundary sample can otherwise bias periodicity.
    for k in d.dtype.names:
        if k in ('cycle','phase_s'):
            continue
        beats=d[k].reshape(cycles,samples+1)
        if not np.array_equal(beats[:-1,-1],beats[1:,0]):
            raise ValueError(f'discontinuous cycle boundary in {k}')
    if (np.min(d['volume_1d'])<=0 or d['cumulative_in'][0]!=0 or
            d['cumulative_distal'][0]!=0):
        raise ValueError('invalid inventory or initial volume transfer')
    storage=sum((x['C']*(d[f"pc_{x['node']}"]-x['Pout']) for x in spec['loads']),start=np.zeros(len(d)))
    v=d['volume_1d']+storage;mass=float(np.max(np.abs(v-v[0]-d['cumulative_in']+d['cumulative_distal'])));storage_err=float(np.max(np.abs(storage-d['load_storage'])))
    if not all(np.all(d[s+'_A']>0) for s in sites):raise ValueError('nonpositive area')
    periodic=[]
    for site in sites:
        for k in ('P','Q','A'):
            beats=d[site+'_'+k].reshape(cycles,samples+1)[-3:];floor={'P':1.,'Q':1e-10,'A':1e-10}[k]
            err=max(float(np.linalg.norm(x-y)/max(np.linalg.norm(y),floor*np.sqrt(len(y)))) for x,y in zip(beats[1:],beats[:-1]));periodic.append(err)
    return meta, spec, network, d, mass, storage_err, periodic


def native(root,out):
    meta,spec,network,d,mass,storage_err,periodic=read_waveforms(root,out)
    if spec.get('viscoelastic_pressure') or any(
            v.get('viscoelastic') or 'phi_visco' in v for v in network['network']):
        raise ValueError('elastic Boileau audit cannot be applied to a wall viscosity experiment')
    T=meta['period'];b=meta['benchmark']
    p=out/'waveforms.csv';cycles=spec['cycles'];samples=spec['samples_per_cycle']
    phase=np.linspace(0,T,samples+1)
    sites={s['name']:s for s in spec['sites']}
    bylabel={v['label']:v for v in network['network']}
    observe=spec.get('observe_vessel_ends',False)
    extra = {}
    if observe:
        ends, checks = read_ends(out,b,network,spec,d)
        extra = signals(b,ends)
        for name, values in extra.items():
            beats = values.reshape(cycles,samples+1)[-3:]
            floor = 1.e-10 if name.endswith(('_A','_Q')) else 1.
            periodic.append(max(float(np.linalg.norm(x-y)/max(np.linalg.norm(y),floor*np.sqrt(len(y))))
                                for x,y in zip(beats[1:],beats[:-1])))
    metrics = []
    for item in meta['references']:
        a = read_ref(root,item)
        s, method = item['site'], item['method']
        if s == 'junction':
            geom = bylabel['aorta']
            source = extra
        else:
            geom = bylabel[sites[s]['vessel']]
            source = d
        r0 = (geom['Rp']+geom['Rd'])/2
        for kind,ref in channels(method,a,difference=observe and b < 4):
            if kind == 'dP':
                y = extra['dP'][-samples-1:]
            elif kind == 'dR':
                y = np.sqrt(source[s+'_A'][-samples-1:]/np.pi)-r0
            else:
                y = source[s+'_'+kind][-samples-1:]
            t = a[:,0]
            if np.min(t)<-1e-10 or np.max(t)>T+1e-10:
                raise ValueError('reference phase outside declared period')
            sim = np.interp(np.clip(t,0,T),phase,y)
            m = table_metrics(ref,sim,kind)
            limit = rms_limit(b,method,kind)
            metrics.append({'site':'inlet_minus_outlet' if kind=='dP' else s,
                            'reference':method,'kind':kind,'samples':len(t),'metrics':m,
                            'limit_rms_pct':limit,'pass':m['rms_pct']<=limit})
    scope = 'elastic midpoint and instantaneous vessel ends' if observe else 'elastic midpoint observations'
    report={'benchmark':b,'scope':scope,'raw_sha256':sha(p.read_bytes()),
            'mapping_sha256':sha((root/'mapping.json').read_bytes()),'mass_m3':mass,
            'storage_error_m3':storage_err,'periodicity_worst_relative_l2':max(periodic),
            'channels':metrics,'pass':mass<1e-12 and storage_err<1e-17 and
            max(periodic)<1e-3 and all(x['pass'] for x in metrics)}
    if observe:
        report['instantaneous_ends'] = checks
    return report

def author_diagnostic(root):
    m=json.loads((root/'mapping.json').read_text());refs={(x['site'],x['method']):read_ref(root,x) for x in m['references']};rows=[]
    for item in m['references']:
        method=item['method'];s=item['site']
        if not method.startswith(('3D','Exp','DCG')):continue
        data=refs[s,method];base='FVM'+method[-2:] if method.endswith(('_P','_Q')) else 'FVM';other=refs[s,base]
        # Only use actual samples in the intersection of supplied phase grids.
        ix=(data[:,0]>=other[0,0])&(data[:,0]<=other[-1,0]);a=data[ix]
        for (kind,y),(_,v) in zip(channels(method,a),channels(base,other)):
            est=np.interp(a[:,0],other[:,0],v);rows.append({'site':s,'reference':method,'kind':kind,'samples':len(a),'metrics':table_metrics(y,est,kind)})
    return rows

def pulse(archive):
    rho=1050.;r=.01;A=np.pi*r*r;beta=400000*.0015/(.75*r);c=np.sqrt(beta/(2*rho));peak=1e-6*rho*c/A
    rows=[]
    for label,mu in [('inviscid',0.),('viscous',.004)]:
        a=archive.arr(1,'NumData/FVM_'+label+'.txt',9);x=a[:,0]
        for j,t in enumerate([.1,.3,.5,.7,.9,1.1,1.3,1.5]):
            y=a[:,j+1]*1000;theory=peak*np.exp(-1e4*(t-x/c-.05)**2)*np.exp(-11*np.pi*mu*x/(rho*c*A))
            rows.append({'model':label,'t_s':t,'author_peak_pa':float(y.max()),'asymptotic_peak_pa':float(theory.max()),'peak_rel_error':float(abs(y.max()-theory.max())/theory.max()),'profile_rel_l2':float(np.linalg.norm(y-theory)/np.linalg.norm(theory))})
    return {'scope':'author FVM vs analytical linear Gaussian/asymptotic damping; no EON output','wave_speed_m_s':float(c),'archive_sha256':archive.hash,'cases':rows}

def audit_pulse(archive,raw,mu):
    from spatial_metrics import compare_spatial
    data=np.genfromtxt(raw,names=True,delimiter=',');label='inviscid' if mu==0 else 'viscous'
    if not all(np.isfinite(data[k]).all() for k in data.dtype.names) or np.any(data['area_m2']<=0):
        raise ValueError('invalid native pulse')
    result=[]
    for method in ('FVM','DCG'):
        a=archive.arr(1,'NumData/'+method+'_'+label+'.txt',9,reference_dg=(method=='DCG'))
        for j,t in enumerate([.1,.3,.5,.7,.9,1.1,1.3,1.5]):
            rows=data[np.isclose(data['t'],t,rtol=0,atol=1e-12)];x=rows['x'];p=rows['pressure_pa']
            if len(x)<100:raise ValueError('missing fixed-time native spatial profile')
            lo,hi=.05,9.95
            m=compare_spatial(a[:,0],a[:,j+1]*1000,x,p,lo,hi,reference_dg=(method=='DCG'))
            result.append({'method':method,'t_s':t,'metrics':m,'pass':m['relative_l2'] is not None and m['relative_l2']<=.15 and m['nrmse_pulse']<=.03})
    return {'scope':'native vs original Boileau pressure profiles; .05–9.95 m interior only','viscosity_pa_s':mu,'raw_sha256':sha(raw.read_bytes()),'archive_sha256':archive.hash,'cases':result,'pass':all(r['pass'] for r in result)}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mapping',type=pathlib.Path);p.add_argument('--native',type=pathlib.Path);p.add_argument('--pulse',type=pathlib.Path);p.add_argument('--mu',type=float,choices=[0.,.004],default=0.);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
    if a.pulse:report=audit_pulse(Archive(a.mapping),a.pulse,a.mu)
    elif a.native:report=native(a.mapping,a.native)
    else:report={'scope':'author FVM vs other supplied reference files; not EON numerical validation','cases':author_diagnostic(a.mapping)}
    a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report,indent=2,allow_nan=False));sys.exit(0 if report.get('pass',True) else 1)
