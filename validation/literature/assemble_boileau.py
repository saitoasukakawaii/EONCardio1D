#!/usr/bin/env python3
"""Combine six publisher-verified Figshare packages, preserving member bytes.
The generated container is not the original Wiley ZIP. Compare against the
user-provided Wiley copy by normalized relative filename + member SHA-256.
"""
import argparse,hashlib,json,pathlib,re,zipfile
from prepare_boileau import Archive,sha

# Observed from the uploaded Wiley ZIP, not assumed equal to Figshare.
WILEY_SHA256='11f1653ca4e97166d6b47ced3c4ebd801a557c9d42edbe8c9ca6811f914a5d45'
EXPECTED={
1:(12,'adfd5eb1b8837f342ef5627dac57ef5051f64f6f70eb323b0f493bdf2b6314ef'),
2:(8,'ab1dfeddca8370a4780acc55a502cc284e6d256a41e3869c3adb855dab0adf83'),
3:(8,'98b305325f01bae0266e5c27b7ec3c8d5d1966f40bfd3ef01bdee861622f716f'),
4:(22,'087d8a8b6b3c3f4c159b60793bc552b9e3ee715b3aca477e3408dac274ad2cf5'),
5:(31,'4147551d6daed96c79a4e9649e530b1506bdb61a5600a6e9a3479ef4ed6d7daf'),
6:(20,'2f3f4e19aa046437f32be028af8742250905379b78ae8ff8f6d8341e6471aa58')}
def assemble(root,out):
    receipt=json.loads((root/'receipt.json').read_text())
    if receipt['article']!=1586944 or receipt['version']!=1 or 'CC0' not in receipt['license']['name']:
        raise ValueError('wrong source receipt')
    if sha((root/'metadata.json').read_bytes())!=receipt['metadata_sha256']:
        raise ValueError('metadata hash mismatch')
    records=[];seen=set()
    with zipfile.ZipFile(out,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=3) as dest:
        for entry in receipt['files']:
            name=entry['name'];match=re.fullmatch(r'Benchmark([1-6])_.+\.zip',name)
            if not match:continue
            b=int(match[1]);path=root/name;raw=path.read_bytes()
            if b in seen or sha(raw)!=entry['sha256'] or hashlib.md5(raw).hexdigest()!=entry['publisher_md5'].lower():
                raise ValueError('duplicate package or failed digest')
            seen.add(b);members={}
            with zipfile.ZipFile(path) as src:
                if sum(i.file_size for i in src.infolist())>256*1024**2:raise ValueError('package exceeds limit')
                for info in src.infolist():
                    if info.is_dir():continue
                    parts=pathlib.PurePosixPath(info.filename).parts
                    if not parts or '..' in parts or info.filename.startswith('/') or '\\' in info.filename or info.file_size>64*1024**2:
                        raise ValueError('unsafe package member')
                    # Accept a case directory wrapping NumData/ExpData, or flat files.
                    ix=[i for i,p in enumerate(parts) if re.fullmatch(r'Benchmark'+str(b)+r'_.+',p)]
                    if ix:parts=parts[ix[-1]+1:]
                    if not parts:raise ValueError('empty member path')
                    if parts[0] in ('NumData','ExpData'):key='/'.join(parts)
                    elif len(parts)==1:key=parts[0]
                    else:
                        # Ignore only known OS metadata; fail on unknown data path.
                        if parts[0]=='__MACOSX' or parts[-1]=='.DS_Store':continue
                        raise ValueError('unrecognized package path: '+info.filename)
                    if key in members:raise ValueError('duplicate package member')
                    members[key]=src.read(info)
            if 'README.txt' not in members:
                item=next(x for x in receipt['files'] if x['name']=='Data_README_1-6_consolidated.txt')
                readme=(root/item['name']).read_bytes()
                if sha(readme)!=item['sha256']:raise ValueError('consolidated README digest mismatch')
                members['README.txt']=readme
            h={n:sha(v) for n,v in members.items() if n.endswith('.txt') and n!='README.txt'}
            digest=sha(''.join(f'{n}\t{h[n]}\n' for n in sorted(h)).encode())
            records.append({'benchmark':b,'package':name,'package_sha256':entry['sha256'],'txt_count':len(h),'txt_aggregate_sha256':digest,'matches_uploaded_wiley':(len(h),digest)==EXPECTED[b]})
            for key,raw in sorted(members.items()):
                dest.writestr(name[:-4]+'/'+key,raw)
    if seen!=set(range(1,7)):raise ValueError('incomplete publisher package set')
    a=Archive(out)
    report={'scope':'derived package from verified Figshare files; Wiley copy equivalence checked separately','wiley_sha256':WILEY_SHA256,'derived_sha256':a.hash,'source_receipt_sha256':sha((root/'receipt.json').read_bytes()),'packages':records,'all_text_members_match_wiley':all(x['matches_uploaded_wiley'] for x in records)}
    out.with_suffix('.provenance.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    if not report['all_text_members_match_wiley']:
        raise ValueError('publisher and uploaded data differ; mapping requires review before native runs')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=pathlib.Path);p.add_argument('output',type=pathlib.Path);a=p.parse_args();assemble(a.source,a.output)
