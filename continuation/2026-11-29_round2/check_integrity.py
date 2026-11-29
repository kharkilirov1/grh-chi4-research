#!/usr/bin/env python3
"""Read-only comparison against the pre-round byte baselines."""
from pathlib import Path
import hashlib, json, os

HERE = Path(__file__).resolve().parent

def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def main():
    pc = os.name == 'nt'
    baseline = HERE / ('PC_BASELINE.json' if pc else 'LOCAL_BASELINE.json')
    saved = json.loads(baseline.read_text(encoding='utf-8'))
    roots = saved['roots'] if pc else [{'path': str(HERE.parents[1]), 'files': saved['files']}]
    reports = []
    for entry in roots:
        root = Path(entry['path'])
        changed, missing = [], []
        for row in entry['files']:
            f = root / row['path']
            if not f.is_file():
                missing.append(row['path'])
            elif f.stat().st_size != row['bytes'] or sha(f) != row['sha256']:
                changed.append(row['path'])
        registry = json.loads((root/'tickets/index.json').read_text(encoding='utf-8-sig'))
        manifests = {}
        for rel in ('inventory/SOURCE_MANIFEST.json', 'inventory/SOURCE_SHA256SUMS.txt'):
            expected = next(row for row in entry['files'] if row['path'] == rel)
            manifests[rel] = {'sha256': sha(root/rel), 'unchanged': sha(root/rel) == expected['sha256']}
        reports.append({'root': str(root), 'protected_files': len(entry['files']),
                        'changed': changed, 'missing': missing,
                        'registry_grh_proved': registry['grh_proved'], 'source_manifests': manifests,
                        'passed': not changed and not missing and registry['grh_proved'] is False
                                  and all(row['unchanged'] for row in manifests.values())})
    result = {'assertion_status': 'вычислено', 'grh_proved': False,
              'status': 'PASSED' if all(row['passed'] for row in reports) else 'FAILED',
              'baseline_sha256': sha(baseline), 'roots': reports,
              'protected_files_checked': sum(row['protected_files'] for row in reports)}
    target = HERE / ('INTEGRITY_PC.json' if pc else 'INTEGRITY_LOCAL.json')
    target.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n', encoding='utf-8', newline='\n')
    print(json.dumps(result, ensure_ascii=False))
    return 0 if result['status'] == 'PASSED' else 1

if __name__ == '__main__':
    raise SystemExit(main())
