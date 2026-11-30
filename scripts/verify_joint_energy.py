#!/usr/bin/env python3
"""Verify the joint-energy package; optionally reproduce five independent programs.

--source-only uses the Python standard library. It checks the complete manifest,
provenance, original ZIP and internal hashes, saved finite reports, and exact
rational sign/global certificates. Full mode uses mpmath, numpy and python-flint
through the frozen programs, after deleting all five copied JSON outputs.
Neither mode verifies an all-D analytic theorem or the infinite TARGET.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from decimal import Decimal, getcontext
from fractions import Fraction as F
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parent.parent
PACKAGE = 'continuation/2026-11-30_joint_energy_partial_audit'
ARCHIVE_SHA = '2234f7ce4b21aaf7187317494e201eb9fdf28a86c4d91fd875fd5ed58ebb7ff1'
PROGRAMS = (
    ('lowheight', 'check_lowheight.py', 'lowheight_checks.json', 'EXPECTATIONS.md', 'script_sha256'),
    ('far_scales', 'check_far_scales.py', 'far_scales_checks.json', 'EXPECTATIONS.md', 'script_sha256'),
    ('growth', 'check_growth.py', 'growth_checks.json', 'EXPECTATIONS.md', 'source_script_sha256'),
    ('sign', 'check_sign_certificate.py', 'sign_certificate.json', 'EXPECTATIONS.md', 'source_sha256'),
    ('global', 'check_global.py', 'global_checks.json', 'GLOBAL_EXPECTATIONS.md', 'script_sha256'),
)
UNSUPPORTED = (
    'infinite_bounded_subsequence_proved', 'infinite_bounded_subsequence_verified',
    'bounded_phase_zero_subsequence_proved', 'phase_zero_increment_bound_proved',
    'all_D_analytical_theorems_machine_verified', 'all_D_analytic_theorems_machine_verified',
    'countermodels_refute_original_target', 'new_lean_declarations', 'new_lean_theorems_verified',
    'literature_priority_assessed',
)
getcontext().prec = 100


def require(ok, label):
    if not ok:
        raise ValueError(label)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def num(x):
    require(not isinstance(x, bool), 'Boolean used as number')
    value = Decimal(str(x))
    require(value.is_finite(), 'Nonfinite number')
    return value


def close(a, b, label, tol='1e-55'):
    x, y = num(a), num(b)
    require(abs(x-y) <= num(tol)*(1+abs(y)), label)


def rational(record):
    if isinstance(record, list):
        return F(int(record[0]), int(record[1]))
    return F(int(record['numerator']), int(record['denominator']))


def read_json(path):
    def unique(pairs):
        out = {}
        for k, v in pairs:
            require(k not in out, 'Duplicate JSON key: '+k)
            out[k] = v
        return out
    def reject(value):
        raise ValueError('Nonfinite JSON value: '+value)
    data = json.loads(Path(path).read_text(encoding='utf-8'), object_pairs_hook=unique,
                      parse_constant=reject)
    def finite_tree(value):
        if isinstance(value, dict):
            for v in value.values(): finite_tree(v)
        elif isinstance(value, list):
            for v in value: finite_tree(v)
        elif isinstance(value, float):
            require(math.isfinite(value), 'Nonfinite JSON float')
    finite_tree(data)
    return data


def safe_name(name):
    p = PurePosixPath(name)
    require(name and not p.is_absolute() and '..' not in p.parts and '\\' not in name
            and p.as_posix() == name and name != '.', 'Unsafe path: '+name)
    return name


def inventory(directory):
    return {p.relative_to(directory).as_posix(): digest(p) for p in directory.rglob('*')
            if p.is_file() and '__pycache__' not in p.parts}


def parse_manifest(text):
    out = {}
    for line in text.splitlines():
        sha, name = line.split('  ', 1)
        safe_name(name)
        require(re.fullmatch('[0-9a-f]{64}', sha) and name not in out, 'Malformed manifest')
        out[name] = sha
    return out


def false_flags(data, flags):
    for flag in flags:
        require(data.get(flag) is False, 'Unsupported or missing false flag: '+flag)


def check_package():
    directory = ROOT/PACKAGE
    for path in directory.rglob('*'):
        require(not path.is_symlink(), 'Symlinks are not accepted in archived package')
    manifest = parse_manifest((directory/'SHA256SUMS.txt').read_text(encoding='utf-8'))
    actual = inventory(directory)
    require('SHA256SUMS.txt' not in manifest, 'Manifest cannot include itself')
    require({k:v for k,v in actual.items() if k != 'SHA256SUMS.txt'} == manifest,
            'Complete package manifest differs from actual files')
    provenance = read_json(directory/'PUBLICATION_PROVENANCE.json')
    require(provenance.get('schema_version') == 1, 'Unknown provenance version')
    false_flags(provenance, UNSUPPORTED)
    for flag in ('original_user_archive_bytes_verified', 'original_user_archive_proofs_reviewed',
                 'independent_recomputation'):
        require(provenance.get(flag) is True, 'Missing provenance scope: '+flag)
    false_flags(provenance, ('original_user_cpp_executed',
                            'original_user_all_numeric_rows_independently_recomputed'))
    expected = set()
    for subdir, script, output, expectations, _ in PROGRAMS:
        files = [script, output, expectations,
                 'GLOBAL_REVIEW_RU.md' if subdir == 'global' else 'REPORT_RU.md']
        if subdir == 'sign': files.append('REVIEW_RU.md')
        expected.update(subdir+'/'+f for f in files)
    imported = provenance['imported_independent_audit_artifacts']
    require(len(imported) == 21 and len(expected) == 21, 'Expected 21 frozen audit artifacts')
    seen = set()
    for item in imported:
        name = safe_name(item['published_file'])
        require(name in expected and name not in seen, 'Unexpected/repeated imported artifact')
        require(item['adaptations'] == [], 'Frozen source adaptations are not accepted')
        require(item['original_sha256'] == item['published_sha256'] == manifest.get(name),
                'Imported source changed: '+name)
        seen.add(name)
    require(seen == expected, 'Missing frozen artifact provenance')
    require({n for n in manifest if n.split('/')[0] in {p[0] for p in PROGRAMS}} == expected,
            'Unexpected files inside frozen modules')
    for name in ('README.md','INPUT_CLAIMS_RU.md','AUDIT_RU.md','QWEN_NEXT_TASK_RU.md',
                 'PUBLICATION.md','PUBLICATION_PROVENANCE.json'):
        require(name in manifest, 'Missing package document: '+name)
    original = provenance['original_user_archive']
    archive = directory/safe_name(original['published_file'])
    extracted = directory/safe_name(original['extracted_directory'])
    require(original['sha256'] == ARCHIVE_SHA == digest(archive), 'Original ZIP hash differs')
    require(original['bytes'] == archive.stat().st_size == 30030, 'Original ZIP size differs')
    require(original['extracted_files'] == 10 and original['internal_hashes_checked'] == 9,
            'Original archive inventory metadata differs')
    with zipfile.ZipFile(archive) as z:
        entries = z.infolist()
        require(len(entries) == 10 and len({v.filename for v in entries}) == 10,
                'Original ZIP entry count/repetition')
        for entry in entries:
            name = safe_name(entry.filename)
            require(not entry.is_dir() and (extracted/name).is_file(), 'Missing original ZIP entry')
            require(z.read(entry) == (extracted/name).read_bytes(), 'Original extracted bytes differ')
        require(set(inventory(extracted)) == {e.filename for e in entries}, 'Unexpected extracted files')
    internal = parse_manifest((extracted/'SHA256SUMS.txt').read_text())
    require(len(internal) == 9 and set(internal) == set(inventory(extracted))-{'SHA256SUMS.txt'},
            'Original internal manifest coverage differs')
    require(all(digest(extracted/n) == sha for n,sha in internal.items()), 'Original internal hash differs')
    sig = provenance['rigorous_finite_sign_certificate']
    require(sig['D'] == 22027 and F(sig['old_new_term_strict_lower_bound']) == F(3,50)
            and F(sig['M_minus_O_strict_lower_bound']) == F(9,100), 'Provenance sign claims differ')
    return {'manifest_entries':len(manifest), 'frozen_artifacts':21,
            'original_zip_sha256':ARCHIVE_SHA, 'original_zip_entries':10,
            'original_internal_hashes':9, 'original_cpp_executed':False}


def exact_counts(data, expected, field='counts'):
    require(data[field] == expected, 'Finite coverage counts differ: '+field)


def check_lowheight(data, location):
    require(data['status'] == 'all finite controls passed', 'Low-height status')
    expected = dict(exact_smooth_convolution=286,exact_d_integral=81,exact_radical_bijection=4160,
        exact_divisibility_transfer=41600,exact_removed_prime_weight=8357,exact_positive_mean=128,
        exact_divisible_mean=1280,exact_removed_prime_mean=1280,exact_step_grouping=352,
        exact_signed_balance=24,numerical_odd_index_bound=64,numerical_strengthened_budget=72)
    exact_counts(data, expected)
    require(data['exact_total'] == 57548 and data['numerical_total'] == 136, 'Low-height totals')
    rows = data['finite_budgets']
    require(len(rows) == 36 and {(r['D'],r['R']) for r in rows}
            == {(d,r) for d in (8,12,20,32,50,80) for r in (1,2,3,5,10,20)}, 'Low-height cases')
    for row in rows:
        for tag in ('JJ','BJ'):
            require(0 <= num(row[tag+'_norm_majorant']) <= num(row[tag+'_budget']), 'Finite low-height budget')
    require([r['D'] for r in data['balance_samples']] == [2,3,5,8,12,18], 'Exact balance cases')
    return {'exact_cases':57548, 'numerical_diagnostics':136, 'finite_budgets_checked':36}


def check_far(data, location):
    require(data['status'] == 'PASSED_FINITE_CONTROLS', 'Far-scales status')
    false_flags(data, ('transcendental_diagnostics_are_interval_certificates',
        'all_D_analytical_theorems_machine_verified','infinite_bounded_subsequence_proved',
        'new_lean_theorems_verified','original_user_archive_verified',
        'original_user_archive_executed','countermodel_preserves_original_coefficients'))
    expected = dict(second_difference_log_vectors=3280,reconstruction_log_vectors=1020,
        odd_linear_sum_bounds=1000,odd_reciprocal_square_bounds=100,
        normalization_coefficients=2016,near_cut_counterexample=1)
    exact_counts(data,expected,'exact_counts')
    cert = data['near_cut_certificate']
    vv = [rational(v) for v in cert['weighted_vectors']]
    require(vv == [F(1),F(-2),F(1)] and cert['K'] == 2, 'Near-cut input')
    near, far = sum(v*v for v in vv), F()
    for n in range(3):
        for m in range(n+1,3):
            if m >= 2*(n+1)**2: far += 2*vv[n]*vv[m]
            else: near += 2*vv[n]*vv[m]
    require((rational(cert['near']),rational(cert['far']),rational(cert['total']))
            == (near,far,sum(vv)**2) == (F(-2),F(2),F()), 'Exact near-cut certificate')
    require(rational(data['rational_constant_ceiling']) == F(405,256) < F(8,5), 'Sharp rational constant')
    pairs = data['pair_diagnostics']
    require(len(pairs) == 26 and len({(r['D'],r['E']) for r in pairs}) == 26, 'Far pair coverage')
    for row in pairs:
        close(num(row['full_pair'])-num(row['scalar_term']),row['residual'],'Scalar split')
        require(abs(num(row['residual'])) <= num(row['sharpened_bound']), 'Far residual bound')
        close(abs(num(row['residual']))/num(row['sharpened_bound']),row['ratio'],'Far ratio')
        require(all(0 <= num(x) < Decimal('1e-65') for x in row['errors'].values()), 'Far precision')
    require(len(data['primitive_diagnostics']) == len(data['variation_diagnostics']) == 6,'Far diagnostic coverage')
    for row in data['primitive_diagnostics']:
        require(0 <= num(row['supremum_at_breakpoints']) <= num(row['bound']), 'Primitive bound')
    for row in data['variation_diagnostics']:
        close(num(row['jump_variation'])+num(row['continuous_variation']),row['actual_variation'],'Variation sum')
        require(0 <= num(row['actual_variation']) <= num(row['coefficient_bound'])
                <= num(row['odd_coarse_bound']), 'Variation bounds')
    return {'exact_cases':sum(expected.values()), 'pair_diagnostics':26,
            'exact_near_cut_reconstructed':True}


def check_growth(data, location):
    require(data['status'] == 'passed', 'Growth status')
    false_flags(data, ('large_D_sign_recomputed_here','original_archive_fully_verified_here',
        'all_D_machine_proof','TARGET_proved','new_Lean_theorem','PNT_estimates_numerically_certified'))
    expected = {'exact_log_vector_tail_identity_count':4058,'abel_identity_count':417,
        'absolute_majorant_diagnostic_count':800,'logarithm_sum_majorant_checks':1600,
        'split_sufficient_condition_checks':72}
    require(all(data[k] == v for k,v in expected.items()), 'Growth coverage counts')
    require(0 <= num(data['abel_max_abs_error']) < Decimal('1e-60')
            and 0 <= num(data['absolute_majorant_max_ratio']) <= 1, 'Growth numerical checks')
    require(len(data['split_threshold_rows']) == 6, 'Growth threshold count')
    for row in data['split_threshold_rows']:
        k = num(row['kappa'])
        require(num(row['T0']) == max(Decimal(10),4*(k+1)**2), 'Explicit threshold')
    inspected = data['inspected_original_files']
    require(len(inspected) == 5, 'Original inspected-file coverage')
    for row in inspected:
        require(digest(location.parent/'input/original'/safe_name(row['file'])) == row['sha256'],
                'Growth original source hash')
    return {'exact_tail_cases':4058,'abel_diagnostics':417,'original_source_hashes_checked':5}


def interval(record):
    den = int(record['denominator'])
    require(den > 0, 'Nonpositive interval denominator')
    lo, hi = F(int(record['lower_numerator']),den), F(int(record['upper_numerator']),den)
    require(lo <= hi and F(record['lower']) <= lo <= hi <= F(record['upper']),
            'Rational interval or printed outward endpoints disagree')
    return lo, hi


def check_sign(data, location):
    require(data['status'] == 'PASSED' and data['D'] == 22027, 'Sign certificate status/scale')
    require(data['coefficient_bits'] == 128 and data['arb_bits'] == 224, 'Sign precision')
    require(data['raw_events'] == 2984396 and data['distinct_event_locations'] == 2522819,
            'Rational event coverage')
    for key in ('rational_event_order_verified','no_jumps_in_endpoint_enclosures',
                'independent_arithmetic_tail_check','original_coefficients'):
        require(data[key] is True, 'Missing sign-certificate property: '+key)
    false_flags(data,('target_proved','all_scale_machine_proof','new_lean_declarations'))
    values = {k:interval(data[k]) for k in ('I_D','I_2D','cross','M_minus_O','N_event','N_arithmetic_tail')}
    require(values['cross'][0] > F(3,50) and values['M_minus_O'][0] > F(9,100),
            'Claimed strict finite sign lower bounds do not follow')
    require(all(values[k][0] >= 0 for k in values), 'Negative certified positive quantity')
    x,y=values['N_event'],values['N_arithmetic_tail']
    require(max(x[0],y[0]) <= min(x[1],y[1]), 'Independent new-band intervals do not overlap')
    require(data['proved_finite_statements'] == ['X(22027)>3/50','M(22027)-O(22027)>9/100'],
            'Unexpected finite sign statements')
    return {'rational_intervals_checked':6,'strict_cross_lower':'3/50',
            'strict_M_minus_O_lower':'9/100','TARGET_proved':False}


def check_global(data, location):
    require(data['status'] == 'PASSED_FINITE_CONTROLS','Global status')
    false_flags(data,('floating_arithmetic_used','all_D_analytical_theorems_machine_verified',
        'infinite_bounded_subsequence_proved','new_lean_theorems_verified',
        'original_arithmetic_coefficients_tested','original_user_archive_executed','original_user_archive_verified'))
    exact_counts(data,dict(A1_exact_identity=720,B2_weighted_tail=780,C_large_inner_block_pairs=535706),'exact_counts')
    require(data['additional_exact_counts'] == {'C_root_boundary_and_block_cardinality_cases':396}, 'Global boundary count')
    selected=data['selected_exact_certificates']
    row=selected['A1']; t,h,N=rational(row['T0']),rational(row['h']),row['N']; tn=t+N*h
    lhs=sum((t+(n+1)*h for n in range(N)),F())/tn**2
    upper=1/(2*h)+1/(2*tn); correction=t*(t+h)/(2*h*tn**2)
    require(rational(row['TN']) == tn and rational(row['lhs']) == lhs == upper-correction
            and rational(row['upper']) == upper and rational(row['subtracted_correction']) == correction,
            'Exact accumulation certificate')
    row=selected['B2']; M,N=row['M'],row['N']
    p=lambda m:F((-1)**m*(m*m+3*m),m+1)+F(7*m+2,5)
    lhs=sum(((N-1-m)*(p(m+2)-2*p(m+1)+p(m)) for m in range(M,N-1)),F())
    rhs=p(N)-p(M)-(N-M)*(p(M+1)-p(M))
    require(rational(row['lhs']) == rational(row['rhs']) == lhs == rhs
            and rational(row['pN_minus_pM']) == p(N)-p(M)
            and rational(row['initial_first_difference']) == p(M+1)-p(M)
            and row['initial_difference_multiplier'] == N-M, 'Exact scalar tail telescope')
    require(len(selected['C']) == 4, 'Retained block coverage')
    for row in selected['C']:
        k,n=row['K'],row['N']; start=math.isqrt((n-1)//k)+1; size=max(0,n-1-start)
        require(row['block_start'] == start and row['block_end'] == n-2 and row['block_size'] == size
                and row['pair_count'] == size*(size-1)//2 and k*start**2 >= n
                and k*(start-1)**2 < n, 'Exact retained block certificate')
    return {'exact_reported_cases':sum(data['exact_counts'].values())+396,
            'selected_exact_certificates_reconstructed':6}


VALIDATORS = dict(lowheight=check_lowheight,far_scales=check_far,growth=check_growth,
                  sign=check_sign,**{'global':check_global})


def validate_module(base, program):
    subdir,script,output,expectations,hash_key=program
    location=base/subdir; data=read_json(location/output)
    require(data[hash_key] == digest(location/script), 'Embedded source hash differs: '+subdir)
    if subdir != 'sign':
        require(data['expectations_sha256'] == digest(location/expectations), 'Expectations hash differs: '+subdir)
    else:
        require((location/expectations).is_file(), 'Sign expectations missing')
    return data,VALIDATORS[subdir](data,location)


def compare_reports(saved,fresh,path):
    if path == 'sign/runtime_seconds':
        require(num(fresh) > 0,'Invalid sign runtime')
        return
    if saved == fresh: return
    require(type(saved) is type(fresh), 'Fresh JSON type differs: '+path)
    if isinstance(saved,dict):
        require(saved.keys() == fresh.keys(),'Fresh JSON keys differ: '+path)
        for k in saved: compare_reports(saved[k],fresh[k],path+'/'+k)
    elif isinstance(saved,list):
        require(len(saved) == len(fresh),'Fresh JSON coverage differs: '+path)
        for i,(a,b) in enumerate(zip(saved,fresh)): compare_reports(a,b,path+'/'+str(i))
    elif isinstance(saved,str) and path.split('/')[0] in ('lowheight','far_scales','growth'):
        # Only nonintegral numerical diagnostics permit harmless rounding changes.
        require(not re.fullmatch(r'[+-]?\d+',saved),'Fresh exact integer differs: '+path)
        close(saved,fresh,'Fresh numerical value differs: '+path)
    else:
        require(False,'Fresh exact output differs: '+path)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-only',action='store_true')
    parser.add_argument('--output',default='verification/latest_joint_energy')
    args=parser.parse_args()
    output=(ROOT/args.output).resolve()
    if (ROOT/'verification').resolve() not in output.parents:
        parser.error('Output must be a dedicated subdirectory of verification/')
    output.mkdir(parents=True,exist_ok=True)
    report={'started_utc':datetime.now(timezone.utc).isoformat(),'mode':'source-only' if args.source_only else 'full',
        'source_checks':[],'fresh_checks':[],'TARGET_proved':False,
        'all_D_analytical_theorems_machine_verified':False,'infinite_bounded_subsequence_verified':False,
        'new_lean_declarations':False,'new_lean_theorems_verified':False,
        'original_user_cpp_executed':False,'original_user_all_numeric_rows_independently_recomputed':False,
        'scope':'Integrity and finite certificate verification; no all-D analytic or infinite TARGET proof'}
    try:
        report['package']=check_package()
        report['original_user_archive_bytes_verified']=True
        original=inventory(ROOT/PACKAGE); saved={}
        for program in PROGRAMS:
            name=program[0]; saved[name],details=validate_module(ROOT/PACKAGE,program)
            report['source_checks'].append({'module':name,'status':'PASSED',**details})
        if args.source_only:
            report['fresh_calculations']='not_run'
        else:
            work=output/'work'
            require(not work.exists(),'Choose a fresh output directory; previous receipts are preserved')
            target=work/PACKAGE
            shutil.copytree(ROOT/PACKAGE,target,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
            require(inventory(target) == original,'Fresh copy differs before execution')
            outputs={p[0]+'/'+p[2] for p in PROGRAMS}
            inputs={k:v for k,v in original.items() if k not in outputs}
            for name in outputs:
                (target/name).unlink()
                require(not (target/name).exists(),'Copied output not removed')
            report['copied_outputs_removed_before_recomputation']=5
            # Frozen growth code expects its original relative input path. Supply
            # the verified ten files only in the disposable copy, without edits.
            compat=target/'joint_energy_original_input/extracted'
            shutil.copytree(target/'input/original',compat)
            for name,sha in inventory(compat).items():
                inputs['joint_energy_original_input/extracted/'+name]=sha
            report['fresh_compatibility_input_files']=10
            env=os.environ.copy(); env['PYTHONUTF8']='1'; env['PYTHONDONTWRITEBYTECODE']='1'
            for program in PROGRAMS:
                name,script,filename,_,_=program
                location=target/name; freshpath=location/filename
                require(not freshpath.exists(),'Output exists before its calculation: '+name)
                cmd=[sys.executable,str(location/script)]
                if name == 'sign': cmd.extend(['--output',str(freshpath)])
                log=output/(Path(script).stem+'.log')
                with log.open('w',encoding='utf-8') as stream:
                    process=subprocess.run(cmd,cwd=location,env=env,stdout=stream,
                        stderr=subprocess.STDOUT,timeout=900,check=False)
                require(process.returncode == 0 and freshpath.is_file(),'Fresh calculation failed: '+str(log))
                fresh,details=validate_module(target,program)
                compare_reports(saved[name],fresh,name)
                report['fresh_checks'].append({'module':name,'status':'PASSED',
                    'fresh_report':str(freshpath.relative_to(ROOT)),
                    'fresh_report_sha256':digest(freshpath),**details})
                print('PASSED '+name+'/'+script,flush=True)
            for name,sha in inputs.items():
                require((target/name).is_file() and digest(target/name) == sha,'Copied input changed: '+name)
            require(set(inventory(target)) == set(inputs)|outputs,'Unexpected fresh files')
            require(inventory(ROOT/PACKAGE) == original,'Original package changed during execution')
            check_package()
            report.update(copied_inputs_unchanged=True,original_package_unchanged=True,
                          fresh_calculations='five independent programs recomputed')
        report['status']='PASSED'
    except Exception as error:
        report.update(status='FAILED',error=str(error))
    report['finished_utc']=datetime.now(timezone.utc).isoformat()
    (output/'status.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,ensure_ascii=False,indent=2),flush=True)
    return int(report['status'] == 'FAILED')


if __name__ == '__main__':
    raise SystemExit(main())
