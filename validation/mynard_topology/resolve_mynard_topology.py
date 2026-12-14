#!/usr/bin/env python3
"""Audit Mynard 2015 workbook topology without synthesizing missing connections.
Input is the inventory emitted by inspect_mynard.py from the two supplements.
The output is a review graph, never an executable solver configuration.
"""
import argparse
import hashlib
import json
import pathlib
import re
from collections import defaultdict

# Explicit candidates reviewed against the source workbook. Each occurrence
# must also have a reciprocal declaration on the other segment; aliases are
# rejected if that evidence is absent. No fuzzy matching is used.
ALIASES = {'RVertl':'RVert', 'LRadI':'LRad', 'RDICAI':'RDICA(I)',
           'LDICAI':'LDICA(I)', 'vRRetroManB':'vRRetroMan',
           'vLRetroManB':'vLRetroMan'}
CHAMBERS = {'Left Ventricle','Right Ventricle','LeftAtrium','RightAtrium'}
VALVES = {'AorticValve','PulmonaryValve'}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def resolve(data):
    vessels=data['vessels']; beds=data['beds']
    by={v['abbreviation']:v for v in vessels}
    if len(by)!=len(vessels) or len({v['id'] for v in vessels})!=len(vessels):
        raise ValueError('duplicate vessel identity')
    if len({b['id'] for b in beds})!=len(beds):raise ValueError('duplicate bed identity')
    bed_by=defaultdict(list)
    for b in beds:bed_by[b['abbreviation']].append(b['id'])
    def canonical(token):
        return token if token in by else ALIASES.get(token,token)
    def opposite(side):return 'outlet' if side=='inlet' else 'inlet'
    claims=defaultdict(set); corrected=[]; unmatched=[]; chamber=[]; valves=[]; unprefixed=[]
    bed_ports=defaultdict(lambda:{'inlet':[],'outlet':[]})
    coronary=defaultdict(lambda:{'inlet':[],'outlet':[]})
    for v in vessels:
        name=v['abbreviation']
        for side in ('inlet','outlet'):
            for token in v[side+'_tokens']:
                loc={'vessel_id':v['id'],'abbreviation':name,'side':side,'token':token}
                target=canonical(token)
                if target in by:
                    other=by[target]
                    reciprocal=any(canonical(t)==name for t in other[opposite(side)+'_tokens'])
                    if target!=token:
                        if not reciprocal:
                            unmatched.append(dict(loc,reason='alias lacks reciprocal source declaration',candidate=target));continue
                        corrected.append(dict(loc,target=target,target_id=other['id'],reciprocal_row=other['row']))
                    if target==name:raise ValueError('self-referencing segment: '+name)
                    key=(target,name) if side=='inlet' else (name,target)
                    claims[key].add(side)
                elif token.startswith('VB:'):
                    key=token[3:].strip()
                    m=re.fullmatch(r'(LVmyo|RVmyo|Septalmyo)(\d+)',key)
                    if m and m[1] in bed_by:
                        coronary[key][side].append(v['id'])
                    elif key in bed_by and len(bed_by[key])==1:
                        bed_ports[key][side].append(v['id'])
                    else:unmatched.append(dict(loc,reason='unresolved vascular bed identity'))
                elif token in bed_by and len(bed_by[token])==1 and side=='inlet' and 'Veins' in v['section']:
                    unprefixed.append(dict(loc,bed_id=bed_by[token][0],reason='exact bed abbreviation without VB prefix; review before promotion'))
                elif token in CHAMBERS:chamber.append(loc)
                elif token in VALVES:valves.append(loc)
                else:unmatched.append(dict(loc,reason='unresolved source token'))
    reciprocal=[]; one_sided=[]
    for (src,dst),sides in sorted(claims.items()):
        edge={'upstream':by[src]['id'],'downstream':by[dst]['id'],'names':[src,dst],'declared_by':sorted(sides)}
        (reciprocal if sides=={'inlet','outlet'} else one_sided).append(edge)
    crows=[]
    for name,ports in sorted(coronary.items()):
        region=re.fullmatch(r'(LVmyo|RVmyo|Septalmyo)(\d+)',name)[1]
        crows.append({'instance':name,'template_bed_ids':sorted(bed_by[region]),
                      'arterial_outlets':sorted(ports['outlet']),'venous_inlets':sorted(ports['inlet']),
                      'paired':len(ports['outlet'])==len(ports['inlet'])==1 and len(bed_by[region])==3,
                      'allocation_resolved':False})
    brows=[]
    for name,ports in sorted(bed_ports.items()):
        brows.append({'bed':name,'bed_id':bed_by[name][0],'upstream_vessel_outlets':sorted(ports['outlet']),
                      'downstream_vessel_inlets':sorted(ports['inlet'])})
    # Group endpoint equivalence using only reciprocal 1D connections.
    # This is a partial graph, not a claim that valves or beds can be shorted.
    parent={(v['id'],s):(v['id'],s) for v in vessels for s in ('inlet','outlet')}
    def find(x):
        while parent[x]!=x:
            parent[x]=parent[parent[x]];x=parent[x]
        return x
    valve_vessels={v['vessel_id'] for v in valves if v['side']=='outlet'}
    valve_edges=[e for e in reciprocal if e['upstream'] in valve_vessels]
    for e in reciprocal:
        if e['upstream'] in valve_vessels:continue
        a,b=find((e['upstream'],'outlet')),find((e['downstream'],'inlet'))
        if a!=b:parent[max(a,b)]=min(a,b)
    groups=defaultdict(list)
    for ep in sorted(parent):groups[find(ep)].append({'vessel_id':ep[0],'side':ep[1]})
    junctions=[g for _,g in sorted(groups.items()) if len(g)>1]
    return {'schema':1,'scope':'source-bound partial topology audit; not executable; no guessed connections',
            'source_sha256':data['source_sha256'],'vessel_rows':len(vessels),
            'literal_multiplicity_instances':sum(v['multiplicity'] for v in vessels),
            'alias_corrections':corrected,'unresolved_tokens':unmatched,'unprefixed_bed_candidates':unprefixed,
            'reciprocal_edges':reciprocal,'one_sided_edges':one_sided,'partial_junctions':junctions,
            'bed_ports':brows,'coronary_instances':crows,'heart_chamber_references':chamber,
            'valve_references':valves,'valve_mediated_edges':valve_edges,'runnable':False,
            'blockers':['one-sided or unresolved topology','review unprefixed vascular bed references','explicit valve insertion/orientation',
                        'coronary parameter allocation','bed constitutive laws and initial conditions',
                        'native Mynard elastic/viscoelastic law integration','reference waveforms']}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('inventory',type=pathlib.Path);p.add_argument('output',type=pathlib.Path)
    a=p.parse_args();report=resolve(json.loads(a.inventory.read_text()));report['inventory_sha256']=digest(a.inventory)
    with a.output.open('x',encoding='utf-8') as f:json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({k:len(report[k]) for k in ('alias_corrections','unresolved_tokens','unprefixed_bed_candidates','reciprocal_edges','one_sided_edges','partial_junctions','bed_ports','coronary_instances','heart_chamber_references','valve_references','valve_mediated_edges')},indent=2))

if __name__=='__main__':main()
