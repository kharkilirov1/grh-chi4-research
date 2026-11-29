#!/usr/bin/env python3
"""Compare pre-existing files with the captured immutable Round 3 baselines."""
from pathlib import Path
import argparse,datetime,hashlib,json,platform

HERE=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--mode',choices=['local','pc'],required=True)
ap.add_argument('--output');args=ap.parse_args()
baseline=HERE/('LOCAL_BASELINE.json' if args.mode=='local' else 'PC_BASELINE.json')
b=json.loads(baseline.read_text(encoding='utf-8'))
roots={b['root']:b['files']} if args.mode=='local' else b['roots']
results=[]
for root,files in roots.items():
    r=Path(root);changed=[];missing=[];manifests={}
    for rel,entry in files.items():
        p=r/rel
        if not p.is_file():missing.append(rel);continue
        sha=hashlib.sha256(p.read_bytes()).hexdigest()
        if sha!=entry['sha256']:changed.append({'path':rel,'expected':entry['sha256'],'actual':sha})
        if rel in ['inventory/SOURCE_MANIFEST.json','inventory/SOURCE_SHA256SUMS.txt']:
            manifests[rel]={'sha256':sha,'unchanged':sha==entry['sha256']}
    results.append({'root':root,'protected_file_count':len(files),'changed':changed,
                    'missing':missing,'source_manifests':manifests})
passed=all(not r['changed'] and not r['missing'] for r in results)
out={'status':'PASSED' if passed else 'FAILED','assertion_status':'вычислено — побайтовая SHA256-проверка',
     'grh_proved':False,'timestamp_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
     'platform':platform.platform(),'baseline_sha256':hashlib.sha256(baseline.read_bytes()).hexdigest(),
     'roots':results,'scope':'All files present in the captured baseline; new files are allowed. No baseline/source manifest is rewritten.'}
dest=Path(args.output) if args.output else HERE/f'INTEGRITY_{args.mode.upper()}.json'
dest.write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out,ensure_ascii=False,indent=2))
raise SystemExit(0 if passed else 1)
