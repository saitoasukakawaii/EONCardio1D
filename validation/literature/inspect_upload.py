#!/usr/bin/env python3
"""Inventory uploaded author ZIPs, including one level of nested ZIPs.
Never extract to filesystem, execute archive files, or infer provenance.
The resulting inventory is NOT a publisher-verified receipt.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import stat
import zipfile

MAX_BYTES=2*1024**3
MAX_MEMBER=512*1024**2
MAX_FILES=100000

def safe_name(info):
    name=info.filename
    p=PurePosixPath(name)
    if (not name or '\\' in name or ':' in name or p.is_absolute() or '..' in p.parts
            or stat.S_ISLNK(info.external_attr >> 16) or info.flag_bits & 1):
        raise ValueError('unsafe or encrypted ZIP entry: '+name)
    return name

def scan(z,budget,nested=True):
    records=[];seen=set()
    for info in z.infolist():
        name=safe_name(info)
        if name in seen: raise ValueError('duplicate ZIP entry: '+name)
        seen.add(name)
        if info.is_dir(): continue
        budget['files']+=1;budget['bytes']+=info.file_size
        if info.file_size>MAX_MEMBER or budget['bytes']>MAX_BYTES or budget['files']>MAX_FILES:
            raise ValueError('ZIP inspection limit exceeded')
        h=hashlib.sha256();actual=0;inner=io.BytesIO() if nested and name.lower().endswith('.zip') else None
        with z.open(info) as stream:
            for chunk in iter(lambda:stream.read(1024*1024),b''):
                actual+=len(chunk)
                if actual>info.file_size: raise ValueError('ZIP member size mismatch')
                h.update(chunk)
                if inner is not None: inner.write(chunk)
        if actual!=info.file_size: raise ValueError('ZIP member size mismatch')
        row={'name':name,'bytes':actual,'sha256':h.hexdigest(),'crc32':f'{info.CRC:08x}'}
        if inner is not None:
            with zipfile.ZipFile(inner) as zz: row['members']=scan(zz,budget,False)
        records.append(row)
    return records

def inspect(source):
    h=hashlib.sha256()
    with source.open('rb') as stream:
        for b in iter(lambda:stream.read(1024*1024),b''):h.update(b)
    budget={'files':0,'bytes':0}
    with zipfile.ZipFile(source) as archive: members=scan(archive,budget)
    if not members: raise ValueError('empty ZIP')
    return {'schema':1,'scope':'user-supplied archive inventory, not authenticated author data',
            'publisher_verified':False,'source':source.name,'bytes':source.stat().st_size,
            'sha256':h.hexdigest(),'members':members,'inspection_totals':budget}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();report=inspect(a.source)
    with a.output.open('x',encoding='utf-8') as f: json.dump(report,f,indent=2);f.write('\n')
