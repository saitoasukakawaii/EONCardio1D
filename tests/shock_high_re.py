"""Recheck high-Re snapshots, paired exclusions, refit and actual 1D K."""
from ast import literal_eval
import csv
import math
from statistics import mean
from shock_coupled import check, fixture, run
import high_re as h


def replay():
    stats,table,data,beta = h.evaluate(h.HERE/h.RAW)
    check(len(stats)==313 and len(data)==32, 'sweep size')
    for stem,records in [('runs',list(stats.values())),('fit',data),('gci',table)]:
        with (h.HERE/('high_re_'+stem+'.csv')).open() as f:
            saved = list(csv.DictReader(f))
        check(len(saved)==len(records),'table length')
        for a,b in zip(saved,records):
            for key,x in b.items():
                check(a[key]==x if isinstance(x,str) else
                      math.isclose(float(a[key]),x,rel_tol=1.e-8,abs_tol=1.e-12),stem+' '+key)
    for r in table:
        if r['status']!='pass':
            continue
        c,m,f = (stats[r[k]] for k in ('coarse','medium','fine'))
        for v in (c,m,f):
            check(v['mass']<.01 and v['mach']<.14 and v['drift']<.02,'grid quality')
            if r['target']:
                check(abs(v['Re']/r['target']-1)<=.01,'Re mismatch')
        rate = f['R']/m['R']
        p = math.log((r['K0']-r['K1'])/(r['K1']-r['K2']),rate)
        gci = 1.25*abs(r['K1']/r['K2']-1)/(rate**min(2.,p)-1)
        check(p>0 and abs(r['GCI']-gci)<1.e-10 and gci<=.05 and f['Re']>1000,'GCI replay')
    paired = [r for r in data if r['paired']]
    check(len(paired)%2==0 and len({r['geometry'] for r in paired})>=2,'geometry coverage')
    check(all(r['grid']=='pass' for r in paired),'nonmonotone samples leaked into fit')
    full = {(r['geometry'],r['target'],r['branch']):r for r in table if r['study']=='full'}
    for r in paired:
        x = full[r['geometry'],r['target'],r['branch']]
        check(x['status']=='pass' and abs(x['K2']/r['K']-1)<=.01, 'full Y check')
    check(all(sum(a['geometry']==r['geometry'] and a['target']==r['target'] for a in paired)==2
              for r in paired),'single-leg leakage')
    check(mean(r['left_out_error'] for r in paired)<mean(r['previous_error'] for r in paired),
          'held-out error')
    check(all(not r['paired'] for r in data if r['geometry'] in (18,24)),'reversal control')
    txt = fixture('high-re-fit')
    def read(key):
        return literal_eval(next(x.split(':',1)[1] for x in txt.splitlines() if x.strip().startswith(key+':')))
    coef = read('lossFit')
    lo,hi = read('lossReRange')
    check(len(coef)==5 and min(coef)>=0 and max(abs(i-j) for i,j in zip(beta,coef))<1.e-10, 'parameters')
    check(abs(min(r['Re'] for r in paired)-lo)<.01 and abs(max(r['Re'] for r in paired)-hi)<.01, 'range')
    for test in (txt,txt.replace('u: 0.47','u: 0.32')):
        _,_,_,log,_ = run('high-re-fit',test)
        check(log and not len(log)%3,'empty nodes')
        for i in range(0,len(log),3):
            p,*legs = log[i:i+3]
            up = -p['q']/p['Aref']
            re = 2500*math.hypot(up,1.e-4)
            check(p['in_Re_range']==(lo<=re<=hi)==(test==txt),'out-of-range indicator')
            check(abs(p['q']+sum(r['q'] for r in legs))<1.e-13,'node flux')
            for r,d in zip(legs,(.84,.78)):
                u = r['q']/r['Aref']
                cs = math.cos(math.radians(r['angle_deg']))
                x = d*d/r['design_fraction']
                kv = (u*u+up*up-2*u*up*cs+1.e-8*(1+x*x-2*x*cs))/(u*u+1.e-8)
                k = (coef[0]+coef[1]*kv+coef[2]*up*up/(u*u+1.e-8)
                     +coef[3]*(1/d-1)**2+coef[4]*800/re)
                check(abs(r['K']-k)<1.e-7 and abs(r['dp']-500*k*u*abs(u))<1.e-5
                      and r['loss_power']>=0,'passive local loss')


if __name__=='__main__':
    replay()
