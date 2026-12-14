#!/usr/bin/env python3
"""Read cached original Mynard 2015 supplement cells; preserve unresolved tokens.
Produces an SI source inventory, not a runnable complete closed loop.
"""
import argparse, hashlib, json, math, pathlib, re, zipfile
from collections import Counter
from xml.etree import ElementTree as ET
MMHG=133.322387415
NS={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}

def sheet(path,width):
    with zipfile.ZipFile(path) as z:
        names=[n for n in z.namelist() if re.fullmatch(r'xl/worksheets/sheet\d+\.xml',n)]
        if len(names)!=1:raise ValueError('expected one original worksheet')
        strings=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            root=ET.fromstring(z.read('xl/sharedStrings.xml'))
            strings=[''.join(t.text or '' for t in i.findall('.//m:t',NS)) for i in root.findall('m:si',NS)]
        root=ET.fromstring(z.read(names[0]));out=[]
        for row in root.findall('.//m:sheetData/m:row',NS):
            cells=[None]*width
            for c in row.findall('m:c',NS):
                addr=re.fullmatch(r'([A-Z]+)(\d+)',c.attrib['r']);i=0
                for ch in addr[1]:i=i*26+ord(ch)-64
                if i>width:continue
                v=c.find('m:v',NS);typ=c.attrib.get('t','n')
                if typ=='inlineStr':value=''.join(x.text or '' for x in c.findall('.//m:t',NS))
                elif v is None or v.text is None:
                    if c.find('m:f',NS) is not None:raise ValueError('uncached formula '+c.attrib['r'])
                    continue
                elif typ=='s':value=strings[int(v.text)]
                elif typ in ('str','inlineStr'):value=v.text
                elif typ=='n':value=float(v.text)
                else:raise ValueError('unsupported cell '+c.attrib['r'])
                cells[i-1]=value
            out.append((int(row.attrib['r']),cells))
    return out

def run(vessel_file,bed_file):
    vs=[];beds=[];sections=Counter();instances=Counter();section='';unindexed=[]
    for row,r in sheet(vessel_file,8):
        if isinstance(r[0],str) and not r[0].startswith(('Supplemental','Note')):section=r[0]
        if not isinstance(r[0],(int,float)):continue
        ident=int(r[0]);name,abbr=r[1:3];L,Ai,Ao=r[3:6]
        if not isinstance(name,str) or not isinstance(abbr,str) or not all(isinstance(x,(int,float)) and math.isfinite(x) and x>0 for x in (L,Ai,Ao)):
            raise ValueError('bad geometry row '+str(row))
        m=re.search(r'\[x(\d+)\]',name);n=int(m[1]) if m else 1
        sections[section]+=1;instances[section]+=n
        vs.append(dict(id=ident,row=row,section=section,name=name,abbreviation=abbr,multiplicity=n,length_m=L*.01,area_in_m2=Ai*1e-4,area_out_m2=Ao*1e-4,inlet_tokens=[t.strip() for t in str(r[6]).split(',')],outlet_tokens=[t.strip() for t in str(r[7]).split(',')]))
    section=''
    for row,r in sheet(bed_file,6):
        if isinstance(r[0],str) and not r[0].startswith(('Supplemental','Note')):section=r[0]
        if not isinstance(r[0],(int,float)):
            if r[1]=='Liver (arterial)':unindexed.append(dict(row=row,raw=r))
            continue
        ident=int(r[0]);R,Ca,Cv=r[3:6]
        if not all(isinstance(x,(int,float)) and math.isfinite(x) and x>=0 for x in (R,Ca,Cv)):raise ValueError('bad bed parameter row '+str(row))
        beds.append(dict(id=ident,row=row,section=section,name=r[1],abbreviation=r[2],resistance_pa_s_m3=R*MMHG*1e6,arterial_compliance_m3_pa=Ca*1e-6/MMHG,venous_compliance_m3_pa=Cv*1e-6/MMHG))
    if [x['id'] for x in vs]!=list(range(1,397)) or [x['id'] for x in beds]!=list(range(1,57)) or len({x['abbreviation'] for x in vs})!=396:raise ValueError('unexpected source identifiers')
    names={x['abbreviation'] for x in vs};bednames={x['abbreviation'] for x in beds};unknown=[];coronary=[];heart=[]
    for v in vs:
        for side in ('inlet','outlet'):
            for token in v[side+'_tokens']:
                key=token.removeprefix('VB:').strip()
                if token in names or key in bednames:continue
                x=dict(id=v['id'],abbreviation=v['abbreviation'],side=side,token=token)
                if re.fullmatch(r'(LVmyo|RVmyo|Septalmyo)\d+',key):coronary.append(x)
                elif token in ('Left Ventricle','Right Ventricle','AorticValve','PulmonaryValve','LeftAtrium','RightAtrium'):heart.append(x)
                else:unknown.append(x)
    return {'scope':'source inventory and SI conversion; no guessed aliases or coronary allocation; not executable','source_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (vessel_file,bed_file)},'vessel_rows':len(vs),'explicit_multiplicity_instances':sum(instances.values()),'section_rows':dict(sections),'section_instances':dict(instances),'bed_rows':len(beds),'distinct_bed_abbreviations':len(bednames),'unindexed_parameter_rows':unindexed,'heart_interface_tokens':heart,'coronary_instance_tokens':coronary,'unresolved_connections':unknown,'vessels':vs,'beds':beds,'runnable':False}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('vessels',type=pathlib.Path);p.add_argument('beds',type=pathlib.Path);p.add_argument('output',type=pathlib.Path);a=p.parse_args();r=run(a.vessels,a.beds);a.output.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n');print(json.dumps({k:v for k,v in r.items() if k not in ('vessels','beds','heart_interface_tokens','coronary_instance_tokens','unresolved_connections')},indent=2));print('Unresolved:',len(r['unresolved_connections']), 'coronary instance refs:',len(r['coronary_instance_tokens']))
