#!/usr/bin/env python3
"""Read-only verification of files that existed before this validation round.

Only this new validation directory receives a result JSON. Original sources,
registries, and their manifests are never written by this script.
"""
from __future__ import annotations
import hashlib
import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def main() -> int:
    pc = os.name == 'nt'
    baseline = HERE / ('baseline_integrity.json' if pc else 'LOCAL_BASELINE.json')
    saved = json.loads(baseline.read_text(encoding='utf-8'))
    roots = saved['roots'] if pc else [{'path': str(HERE.parents[1]), 'files': saved['files']}]
    reports = []
    for entry in roots:
        root = Path(entry['path'])
        changed, missing, errors = [], [], []
        for item in entry['files']:
            path = root / item['path']
            if not path.is_file():
                missing.append(item['path'])
                continue
            try:
                if path.stat().st_size != item['bytes'] or sha256(path) != item['sha256']:
                    changed.append(item['path'])
            except OSError as error:
                errors.append({'path': item['path'], 'error': str(error)})
        registry = root / 'tickets/index.json'
        grh_proved = json.loads(registry.read_text(encoding='utf-8-sig')).get('grh_proved')
        manifests = {}
        for name in ('inventory/SOURCE_MANIFEST.json', 'inventory/SOURCE_SHA256SUMS.txt'):
            expected = next((f for f in entry['files'] if f['path'] == name), None)
            manifests[name] = {'sha256': sha256(root/name),
                               'matches_baseline': expected is not None and sha256(root/name) == expected['sha256']}
        reports.append({'root': str(root), 'protected_files_checked': len(entry['files']),
                        'changed': changed, 'missing': missing, 'read_errors': errors,
                        'registry_grh_proved': grh_proved, 'original_manifests': manifests,
                        'passed': not changed and not missing and not errors and grh_proved is False
                                  and all(m['matches_baseline'] for m in manifests.values())})
    result = {'assertion_status': 'вычислено', 'grh_proved': False,
              'status': 'PASSED' if all(r['passed'] for r in reports) else 'FAILED',
              'baseline_file': baseline.name, 'baseline_sha256': sha256(baseline),
              'scope': 'Byte hashes of pre-existing files; new validation outputs and runtime caches are outside the baseline.',
              'protected_files_checked': sum(r['protected_files_checked'] for r in reports),
              'roots': reports}
    output = HERE / ('INTEGRITY_PC.json' if pc else 'INTEGRITY_LOCAL.json')
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n', encoding='utf-8', newline='\n')
    print(json.dumps(result, ensure_ascii=False))
    return 0 if result['status'] == 'PASSED' else 1


if __name__ == '__main__':
    raise SystemExit(main())
