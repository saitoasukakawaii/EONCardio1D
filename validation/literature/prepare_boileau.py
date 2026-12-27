#!/usr/bin/env python3
"""Boileau 2015 ZIP -> explicit SI cases and provenance-bound traces.
No executable archive code, fitted phase or invented endpoint samples.
"""
import argparse, ast, hashlib, io, json, math, pathlib, re, zipfile
from collections import Counter
import numpy as np
import yaml

# The local NumPy and the older CI build use different integration names.
trapezoid = np.trapezoid if hasattr(np, "trapezoid") else np.trapz

PERIOD={2:1.1,3:.955,4:1.1,5:.827,6:1.}
REF_ORIGIN={2:8.855,3:19.1,4:28.6}
MATTHYS=[('AorticArchII',10),('ThoracicAortaII',17),('LSubclavianI',11),('RIliacFemoralII',29),('LUlnar',14),('RAnteriorTibial',34),('RUlnar',7),('Splenic',20)]
ADAN=[('AorticArchI','aortic_arch_I'),('ThoAortaIII','thoracic_aorta_III'),('AbdomAortaV','abdominal_aorta_V'),('RightCCA','common_carotid_R'),('RightRenal','renal_R'),('RightCommonIliac','common_iliac_R'),('RightICA','internal_carotid_R'),('RightRadial','radial_R'),('RightInternalIliac','internal_iliac_R'),('RightPOstInteross','posterior_interosseous_R'),('RightFemoralII','femoral_R_II'),('RightAntTibial','anterior_tibial_R')]

def sha(b):return hashlib.sha256(b).hexdigest()
class Archive:
    def __init__(self,path,*,adan56_only=False):
        self.path=path;self.files={};self.hash=sha(path.read_bytes())
        with zipfile.ZipFile(path) as z:
            if sum(i.file_size for i in z.infolist())>512*1024**2:raise ValueError('archive exceeds size limit')
            if z.testzip() is not None:raise ValueError('archive CRC failure')
            for info in z.infolist():
                if info.is_dir():continue
                parts=pathlib.PurePosixPath(info.filename).parts
                if '..' in parts or info.file_size>64*1024**2:raise ValueError('unsafe entry')
                match=[(i,re.fullmatch(r'Benchmark([1-6])_.+',p)) for i,p in enumerate(parts)]
                match=[(i,m) for i,m in match if m]
                if len(match)!=1:continue
                i,m=match[0];key=(int(m[1]),'/'.join(parts[i+1:]))
                if key in self.files:raise ValueError('duplicate benchmark member')
                self.files[key]=(info.filename,z.read(info))
        if adan56_only:
            if hashlib.md5(path.read_bytes()).hexdigest()!='efc12fc1e155c781f32b6fc12aed9769' or {b for b,_ in self.files}!={6}:
                raise ValueError('expected Figshare 2386684, ADAN56 v1')
        elif set(b for b,_ in self.files)!=set(range(1,7)):raise ValueError('expected all six benchmark folders')
    def raw(self,b,n):return self.files[b,n][1]
    def arr(self,b,n,cols,*,reference_dg=False):
        a=np.loadtxt(io.BytesIO(self.raw(b,n)),ndmin=2)
        if a.shape[1]!=cols or not np.isfinite(a).all() or len(a)<2:raise ValueError((b,n,'invalid trace'))
        dx=np.diff(a[:,0])
        if reference_dg:
            if b!=1 or n not in ('NumData/DCG_inviscid.txt','NumData/DCG_viscous.txt') or np.count_nonzero(dx==0)!=999 or np.any(dx<0) or dx[0]==0 or dx[-1]==0 or np.any((dx[:-1]==0)&(dx[1:]==0)):
                raise ValueError((b,n,'unexpected DG spatial format'))
        elif np.any(dx<=0):raise ValueError((b,n,'invalid trace'))
        return a
    def receipt(self,b,n):
        name,raw=self.files[b,n];return {'member':name,'bytes':len(raw),'sha256':sha(raw)}

def expression(text,t,T):
    tree=ast.parse(text,mode='eval')
    def visit(n):
        if isinstance(n,ast.Constant) and type(n.value) in (int,float):return n.value
        if isinstance(n,ast.Name) and n.id in ('PI','T','t'):return {'PI':np.pi,'T':T,'t':t}[n.id]
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.UAdd,ast.USub)):return visit(n.operand)*(1 if isinstance(n.op,ast.UAdd) else -1)
        if isinstance(n,ast.BinOp):
            l,r=visit(n.left),visit(n.right)
            if isinstance(n.op,ast.Add):return l+r
            if isinstance(n.op,ast.Sub):return l-r
            if isinstance(n.op,ast.Mult):return l*r
            if isinstance(n.op,ast.Div):return l/r
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=='sin' and len(n.args)==1 and not n.keywords:return np.sin(visit(n.args[0]))
        raise ValueError('unsupported Fourier expression')
    return visit(tree.body)

def inlet(a,b):
    T=PERIOD[b]
    if b==6:
        q=a.arr(b,'inflow.txt',2);q[:,1]*=1e-6
    else:
        lines=a.raw(b,'inflow.txt').decode('ascii').splitlines()
        src=[l.split('=',1)[1] for l in lines if l.startswith('inflow=')]
        if len(src)!=1:raise ValueError('missing Fourier expression')
        t=np.linspace(0,T,10001);q=np.column_stack((t,expression(src[0],t,T)*1e-6))
    if q[0,0]!=0 or abs(q[-1,0]-T)>1e-12 or abs(q[0,1]-q[-1,1])>1e-12 or not np.isfinite(q).all():raise ValueError('invalid periodic input')
    return q

def vessel(label,sn,tn,L,rp,rd,E,pd,pinit,gamma,h=None):
    v=dict(label=str(label),sn=int(sn),tn=int(tn),L=float(L),Rp=float(rp),Rd=float(rd),E=E,Pd=pd,Pinit=pinit,Pext=0.,gamma_profile=gamma,reconstruction='mc',wellBalancedArtery=True)
    if h is not None:v['h0']=float(h)
    return v

def load(node,rp,rd,c,pc=0.,pout=0.):return dict(node=node,Rp=rp,Rd=rd,C=c,Pout=pout,Pc_initial=pc)

def network(a,b):
    vs=[];loads=[];sites=[]
    if b==2:
        vs=[vessel('cca',1,2,.126,.003,.003,700000.,10933.,0.,2,.0003)];loads=[load(2,2.4875e8,1.8697e9,1.7529e-10)];sites=[('mid','cca')]
    elif b==3:
        vs=[vessel('uta',1,2,.24137,.012,.012,400000.,9466.6666666667,0.,9,.0012)];loads=[load(2,1.1752e7,1.1167e8,1.0163e-8)];sites=[('mid','uta')]
    elif b==4:
        vs=[vessel('aorta',1,2,.086,.0086,.0086,500000.,9466.6666666667,0.,9,.001032),*[vessel(n,2,i,.085,.006,.006,700000.,9466.6666666667,0.,9,.00072) for n,i in [('iliac_left',3),('iliac_right',4)]]];loads=[load(i,6.8123e7,3.1013e9,3.6664e-10) for i in (3,4)];sites=[('aorta_mid','aorta'),('iliac_mid','iliac_left'),('iliac_other','iliac_right')]
    elif b==5:
        rows=np.loadtxt(io.BytesIO(a.raw(b,'mesh.txt')))
        if rows.shape!=(37,10):raise ValueError('wrong Matthys mesh')
        for i,s,t,L,rp,rd,h,_,__,R in rows:
            vs.append(vessel('v'+str(int(i)),s+1,t+1,L,rp,rd,1200000.,0.,0.,9,h))
            if R>0:loads.append(load(int(t)+1,0.,float(R)*1e9,0.,432.6,432.6))
            elif R!=-1:raise ValueError('invalid terminal marker')
        sites=[(n,'v'+str(i)) for n,i in MATTHYS]
    elif b==6:
        rows=[x.split() for x in a.raw(b,'mesh.txt').decode('ascii').splitlines() if x.strip()]
        if len(rows)!=77 or any(len(r)!=10 for r in rows):raise ValueError('wrong ADAN mesh')
        for _,s,t,L,rp,rd,R1,R2,C,n in rows:
            vs.append(vessel(n,int(s)+1,int(t)+1,float(L)*.01,float(rp)*.01,float(rd)*.01,225000.,10000.,10000.,2))
            if float(R1)>0:loads.append(load(int(t)+1,float(R1)*1e5,float(R2)*1e5,float(C)*1e-5,10000.))
            elif (float(R1),float(R2),float(C))!=(-1.,-1.,-1.):raise ValueError('invalid terminal marker')
        sites=ADAN
    else:raise ValueError(b)
    upstream=Counter(v['sn'] for v in vs);downstream=Counter(v['tn'] for v in vs)
    roots=set(upstream)-set(downstream);ends=set(downstream)-set(upstream)
    if roots!={1} or ends!={x['node'] for x in loads} or len({v['label'] for v in vs})!=len(vs):raise ValueError('invalid topology')
    for v in vs:
        if v['sn']==1:v['inlet']='external'
        if v['tn'] in ends:v['outletType']='external'
    geometry={v['label']:v for v in vs}
    return {'blood':{'rho':1050. if b==5 else 1040. if b==6 else 1060.,'mu':.0025 if b==5 else .004,'sigma':.5},'solver':{'Period':PERIOD[b],'Ccfl':.8,'couplingConservativeJunctions':True},'network':vs},loads,[dict(name=n,vessel=v,location_m=geometry[v]['L']/2) for n,v in sites]

def cycle(a,T):
    k=int(np.floor((a[-1,0]+1e-10)/T))-1
    start=k*T;end=(k+1)*T
    if k<1 or a[0,0]>start or a[-1,0]<end-1e-10:raise ValueError('no full covered reference beat')
    return start,end

def table_metrics(ref,sim,kind):
    ref=np.asarray(ref);sim=np.asarray(sim);peak=np.max(ref)
    scale=ref if kind=='P' else np.full_like(ref,peak)
    if np.any(np.abs(scale)<1e-30):raise ValueError('undefined paper error normalization')
    e=(sim-ref)/scale
    return {'rms_pct':float(np.sqrt(np.mean(e*e))*100),'max_pct':float(np.max(np.abs(e))*100),'sys_pct':float((np.max(sim)-peak)/peak*100),'dias_pct':float((np.min(sim)-np.min(ref))/(np.min(ref) if kind=='P' else peak)*100)}

def prepare(a,b,out,dx,*,observe_ends=False,reconstruction="mc"):
    if reconstruction not in ("mc","characteristic_csl"):
        raise ValueError("unsupported Boileau reconstruction")
    if observe_ends and b not in (2,3,4):
        raise ValueError("registered end observations require benchmark 2, 3 or 4")
    cfg,loads,sites=network(a,b);T=PERIOD[b];q=inlet(a,b)
    for v in cfg['network']:
        v['M']=max(4,int(math.ceil(v['L']/dx)))
        v['reconstruction']=reconstruction
    out.mkdir(parents=True,exist_ok=False)
    spec=dict(network_yaml='network.yaml',inlet_file='inflow.dat',cycles={2:12,3:24,4:32,5:24,6:24}[b],samples_per_cycle=round(T*1000),cfl_fraction=.75,boundary='rcr',loads=loads,sites=sites)
    if observe_ends:
        spec['observe_vessel_ends'] = True
    (out/'network.yaml').write_text(yaml.safe_dump(cfg,sort_keys=False));(out/'case.yaml').write_text(yaml.safe_dump(spec,sort_keys=False));np.savetxt(out/'inflow.dat',q,fmt='%.17g')
    refs=[];members={'README.txt','inflow.txt'}
    if b in (5,6):members.add('mesh.txt')
    if b<=4:
        selected=[('mid','')] if b<4 else [('aorta_mid','_AortaMid'),('iliac_mid','_IliacMid')]
        if observe_ends and b == 4:
            # Sec. 4.4 and Fig. 5 specify the distal end of the aorta.
            selected.append(('junction','_Junction'))
        for site,suffix in selected:
            for method in ['FVM','DCG']:
                name='NumData/'+method+suffix+'.txt';v=a.arr(b,name,5 if b<4 else 4);start,end=cycle(v,T);sel=(v[:,0]>=start-1e-10)&(v[:,0]<end-1e-10);rows=v[sel].copy();rows[:,0]-=start
                refs.append((site,method,rows,name));members.add(name)
            name='NumData/3D'+suffix+'.txt';v=a.arr(b,name,5 if b<4 else 4);v[:,0]=(v[:,0]+REF_ORIGIN[b])%T;refs.append((site,'3D',v,name));members.add(name)
    else:
        for method in ['FVM','DCG']:
            for kind in ['P','Q']:
                name=f'NumData/{method}_{kind}.txt';v=a.arr(b,name,len(sites)+1);start,end=cycle(v,T);sel=(v[:,0]>=start-1e-10)&(v[:,0]<end-1e-10);rows=v[sel].copy();rows[:,0]-=start;members.add(name)
                for j,site in enumerate(sites):refs.append((site['name'],method+'_'+kind,rows[:,[0,j+1]],name))
        if b==5:
            shifts=a.raw(5,'time_shifts.txt').decode('utf-16');members.add('time_shifts.txt')
            for site,_ in MATTHYS:
                shift=float(re.search(re.escape(site)+r'\s+tini\s*=\s*([0-9.]+)',shifts).group(1))
                for kind in ['P','Q']:
                    name=f'ExpData/{site}_{kind}.txt';v=a.arr(b,name,2);v[:,0]=(v[:,0]+shift)%T;refs.append((site,'Exp_'+kind,v,name));members.add(name)
    entries=[]
    for site,method,rows,member in refs:
        filename=f'{site}-{method}.csv';np.savetxt(out/filename,rows,delimiter=',',fmt='%.17g');entries.append({'site':site,'method':method,'file':filename,'source':a.receipt(b,member),'sha256':sha((out/filename).read_bytes()),'samples':len(rows)})
    meta={'benchmark':b,'period':T,'archive_sha256':a.hash,'publisher_verified':False,'geometry_count':len(cfg['network']),'load_count':len(loads),'dx_target_m':dx,'cells':sum(v['M'] for v in cfg['network']),'site_count':len(sites),'members':[a.receipt(b,n) for n in sorted(members)],'references':entries,'generated_inputs':{n:sha((out/n).read_bytes()) for n in ('case.yaml','network.yaml','inflow.dat')},'inlet_ml_per_beat':float(trapezoid(q[:,1],q[:,0])*1e6),'note':'Midpoint only; B4 junction and endpoint pressure gradient remain open. Reference samples are not extrapolated to synthesize endpoints; experiment coverage is as supplied.'}
    if b <= 4:
        meta['reference_3d_time_origin_s'] = REF_ORIGIN[b]
    if observe_ends:
        meta['end_observations'] = 'aorta_out' if b == 4 else 'inlet_minus_outlet'
        meta['note'] = 'Instantaneous elastic ends resolved with current Pc and prescribed inflow. Published samples only.'
    (out/'mapping.json').write_text(json.dumps(meta,indent=2)+'\n');return meta

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive',type=pathlib.Path);p.add_argument('output',type=pathlib.Path);p.add_argument('--benchmark',type=int,choices=range(2,7));p.add_argument('--dx',type=float,default=.002)
    p.add_argument('--reconstruction',choices=('mc','characteristic_csl'),default='mc')
    p.add_argument('--observe-ends',action='store_true',help='also sample pressure differences (2/3) or the parent end (4)')
    a=p.parse_args()
    if a.observe_ends and a.benchmark not in (2,3,4):p.error('--observe-ends needs --benchmark 2, 3 or 4')
    z=Archive(a.archive)
    if not math.isfinite(a.dx) or a.dx<=0:raise ValueError('invalid dx')
    for b in [a.benchmark] if a.benchmark else range(2,7):
        m=prepare(z,b,a.output/f'b{b}',a.dx,observe_ends=a.observe_ends,reconstruction=a.reconstruction);print(json.dumps({k:v for k,v in m.items() if k not in ('members','references','generated_inputs')},allow_nan=False))
