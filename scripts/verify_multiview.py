#!/usr/bin/env python3
"""Verify the published audit packages and reproduce the smoothed witness.

Fresh calculations run on a copy. Passing this runner certifies its finite
calculations and package integrity, not the analytical lemmas or GRH.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parent.parent
PACKAGES = [
    'continuation/2026-11-29_qwen_ab_audit',
    'continuation/2026-11-29_round4_audit',
    'continuation/2026-11-29_multiview_audit',
]


def check_manifests():
    results = []
    for name in PACKAGES:
        directory = ROOT / name
        lines = (directory / 'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines()
        checked = set()
        for line in lines:
            expected, relative = line.split('  ', 1)
            path = (directory / relative).resolve()
            if directory.resolve() not in path.parents:
                raise ValueError('Manifest path escaped package: ' + relative)
            actual = hashlib.sha256(path.read_bytes()).hexdigest()
            if actual != expected:
                raise ValueError('SHA-256 mismatch: ' + name + '/' + relative)
            checked.add(relative)
        actual_files = {p.relative_to(directory).as_posix() for p in directory.rglob('*')
                        if p.is_file() and p.name != 'SHA256SUMS.txt'
                        and '__pycache__' not in p.parts}
        if actual_files != checked:
            raise ValueError('Incomplete package manifest: ' + name)
        results.append({'package': name, 'files': len(checked), 'status': 'PASSED'})
    return results


def run(command, cwd, logfile):
    environment = os.environ.copy()
    environment['PYTHONDONTWRITEBYTECODE'] = '1'
    with logfile.open('w', encoding='utf-8') as output:
        result = subprocess.run(command, cwd=cwd, env=environment,
                                stdout=output, stderr=subprocess.STDOUT,
                                timeout=300, check=False)
    if result.returncode:
        raise RuntimeError('Calculation failed; inspect ' + str(logfile))


def compare_csv(reference, actual):
    with reference.open() as stream:
        expected = list(csv.DictReader(stream))
    with actual.open() as stream:
        observed = list(csv.DictReader(stream))
    if len(expected) != 9999 or len(observed) != len(expected):
        raise ValueError('Unexpected number of cutoffs')
    columns = ['A', 'J', 'Q', 'Q_core', 'Q_tail', 'ray_opt_Q', 'linear_opt_Q']
    maxima = {name: 0.0 for name in columns}
    for cutoff, (left, right) in enumerate(zip(expected, observed), start=2):
        if int(left['D']) != cutoff or int(right['D']) != cutoff:
            raise ValueError('Cutoff mismatch')
        for name in columns:
            x, y = float(left[name]), float(right[name])
            if math.isnan(x) and math.isnan(y):
                continue
            if not (math.isfinite(x) and math.isfinite(y)):
                raise ValueError('Unexpected nonfinite value')
            difference = abs(x-y)
            maxima[name] = max(maxima[name], difference)
            if difference > 1e-9:
                raise ValueError(f'Floating recheck mismatch at D={cutoff}, {name}')
    return {'rows': len(observed), 'absolute_tolerance': 1e-9,
            'max_absolute_differences': maxima, 'status': 'PASSED'}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source-only', action='store_true')
    parser.add_argument('--output', default='verification/latest_multiview')
    args = parser.parse_args()
    output = (ROOT / args.output).resolve()
    if (ROOT / 'verification').resolve() not in output.parents:
        parser.error('Output must be a dedicated subdirectory of verification/')
    output.mkdir(parents=True, exist_ok=True)
    report = {'started_utc': datetime.now(timezone.utc).isoformat(),
              'grh_proved': False, 'lean_status_for_new_analytical_claims': 'not_formalized',
              'scope': 'Package integrity and finite floating/Arb calculations only'}
    try:
        report['packages'] = check_manifests()
        source = ROOT / PACKAGES[-1]
        saved = json.loads((source / 'witness_certificates.json').read_text())
        script_hash = hashlib.sha256((source / 'certify_witness.py').read_bytes()).hexdigest()
        if saved['status'] != 'PASSED' or saved['script_sha256'] != script_hash:
            raise ValueError('Stored witness certificate/source mismatch')
        report['stored_interval_certificate'] = {'status':'PASSED', 'bits': saved['bits'],
                                                  'cutoffs':[r['D'] for r in saved['records']]}
        if args.source_only:
            report['status'] = 'SOURCE_CHECKS_PASSED'
            report['fresh_numeric_calculations'] = 'not_run'
        else:
            compiler = shutil.which('g++')
            if compiler is None:
                raise RuntimeError('g++ with OpenMP is required for the complete finite recheck')
            work = output / 'work'
            if work.exists():
                raise RuntimeError('Use a fresh output directory; existing calculations are preserved')
            shutil.copytree(source, work)
            binary = work / ('witness_norm.exe' if os.name == 'nt' else 'witness_norm')
            run([compiler, '-O3', '-std=c++17', '-fopenmp', 'witness_norm.cpp',
                 '-o', str(binary)], work, output / 'compile.log')
            run([str(binary), '10000', 'witness_norms_10000.csv', '2'],
                work, output / 'full_norm_recheck.log')
            report['full_norm_recheck'] = compare_csv(source/'witness_norms_10000.csv',
                                                     work/'witness_norms_10000.csv')
            run([sys.executable, 'certify_witness.py'], work, output / 'arb_recheck.log')
            fresh = json.loads((work/'witness_certificates.json').read_text())
            if fresh['status'] != 'PASSED':
                raise ValueError('Fresh interval calculation did not pass')
            report['fresh_interval_certificate'] = {'status':'PASSED', 'bits': fresh['bits'],
                                                     'cutoffs':[r['D'] for r in fresh['records']]}
            report['status'] = 'PASSED'
    except Exception as error:
        report['status'] = 'FAILED'
        report['error'] = str(error)
    report['finished_utc'] = datetime.now(timezone.utc).isoformat()
    (output/'status.json').write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(report, indent=2), flush=True)
    return 1 if report['status'] == 'FAILED' else 0


if __name__ == '__main__':
    raise SystemExit(main())
