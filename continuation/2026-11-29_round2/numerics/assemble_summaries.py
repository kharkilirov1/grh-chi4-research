#!/usr/bin/env python3
import sys
sys.dont_write_bytecode=True
import argparse,hashlib,json,math
from decimal import Decimal,localcontext
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]

def write(name,data):(HERE/name).write_text(json.dumps(data,indent=2)+'\n')
def family_summary(family):
    expected=14 if family=='dyadic' else 9
    paths=sorted((HERE/family).glob('level_*.json'))
    if len(paths)!=expected:raise RuntimeError((family,'incomplete levels',len(paths),expected))
    rows=[json.loads(p.read_text()) for p in paths]
    levels=[]
    for k,(path,d) in enumerate(zip(paths,rows)):
        assert d['k']==k and d['N']==(3*2**k if family=='dyadic' else 3**(k+1))
        levels.append({'k':k,'N':d['N'],'lnN':math.log(d['N']),
            'delta':float(d['delta']),'eps':float(d['epsilon']),'epsilon':float(d['epsilon']),'eta':float(d['eta']),
            'raw_longdouble':{q:d[q] for q in ['delta','epsilon','eta']},
            'seconds':d['elapsed_seconds'],'peak_parent_rss_kib':d['peak_parent_rss_kib'],
            'maximum_final_system_residual':max(float(x) for x in d['residuals'][-1]['maximum_absolute_by_rhs']),
            'coefficient_file':str(path.relative_to(HERE))})
    steps=[]
    with localcontext() as ctx:
        ctx.prec=50;total=Decimal(0)
        for k,(a,b) in enumerate(zip(rows,rows[1:])):
            d=Decimal(a['delta']);dd=d-Decimal(b['delta']);de=Decimal(a['epsilon'])-Decimal(b['epsilon']);dh=Decimal(a['eta'])-Decimal(b['eta'])
            assert dd>0 and de>0
            alpha=dd/d;zeta=dh*dh/(dd*de);gamma=dh*dh/(d*de);total+=gamma
            steps.append({'k':k,'N':a['N'],'next_N':b['N'],'delta_drop':float(dd),'epsilon_drop':float(de),
                'eta_drop':float(dh),'alpha':float(alpha),'zeta':float(zeta),'gamma_k':float(gamma),
                'partial_sum_gamma':float(total),
                'derived_decimal_strings':{key:str(value) for key,value in [('alpha',alpha),('zeta',zeta),('gamma_k',gamma)]}})
    output={'status':'вычислено; finite diagnostic, not interval','grh_proved':False,'family':family,
        'levels':levels,'steps':steps,'maximum_state_index':expected-1,'maximum_gamma_index':expected-2,
        'gamma8_available':False if family=='ratio3' else True,
        'missing_last_transition_reason':'requires the next uncomputed level',
        'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    write(f'{family}_summary.json',output)
    if family=='dyadic':
        counts={};mismatches=[]
        for row in rows:
            for twin in row['twins']:
                for variant,check in twin['variants'].items():
                    key=twin['label']+'/'+variant
                    item=counts.setdefault(key,{'comparisons':0,'same_binary64_bits':0,'same_print17':0,
                        'same_longdouble_print':0,'raw_longdouble_zero_differences':0,'maximum_abs_raw_longdouble_difference':'0'})
                    item['comparisons']+=1
                    for name in ['same_binary64_bits','same_print17','same_longdouble_print']:item[name]+=int(check[name])
                    diff=abs(Decimal(check['raw_longdouble_difference']))
                    item['raw_longdouble_zero_differences']+=int(diff==0)
                    item['maximum_abs_raw_longdouble_difference']=str(max(diff,Decimal(item['maximum_abs_raw_longdouble_difference'])))
                    if not check['same_binary64_bits']:
                        mismatches.append({'k':row['k'],'N':row['N'],'label':twin['label'],'variant':variant,
                            'direct_hex':twin['delta_direct_binary64_hex'],'formula_hex':check['binary64_hex'],
                            'direct_print17':twin['delta_direct_print17'],'formula_print17':check['print17']})
        write('scaling_twins_summary.json',{'status':'вычислено; actual independent RHS solves',
            'grh_proved':False,'levels':14,'lambda_representations':'rational-rounded longdouble and binary64 promoted to longdouble',
            'counts':counts,'binary64_mismatches':mismatches})
        incs=[]
        for p in sorted((HERE/'coefficients').glob('increment*.json')):
            d=json.loads(p.read_text());incs.append({**{k:v for k,v in d.items() if k not in ['coefficients','source_sha256']},
                'coefficients_file':str(p.relative_to(HERE))})
        assert [r['k'] for r in incs]==list(range(3,11))
        write('coefficient_summary.json',{'status':'вычислено; descriptive data only','grh_proved':False,'increments':incs})
        prior=ROOT/'continuation/2026-11-28_qwen_validation/independent'
        diffs=[]
        for r in rows[10:]:
            prev=json.loads((prior/f"independent_N{r['N']}.json").read_text())
            diffs.append({'N':r['N'],'absolute_differences':{key:str(abs(Decimal(r[key])-Decimal(prev['extended_strings'][key]))) for key in ['delta','epsilon','eta']}})
        write('previous_round_comparison.json',{'status':'вычислено','grh_proved':False,'levels':diffs})
    print(json.dumps({'family':family,'states':len(levels),'steps':len(steps),'last_state':levels[-1],'last_step':steps[-1]},indent=2))

def main():
    p=argparse.ArgumentParser();p.add_argument('--family',choices=['dyadic','ratio3','all'],default='all');a=p.parse_args()
    for f in (['dyadic','ratio3'] if a.family=='all' else [a.family]):family_summary(f)
if __name__=='__main__':main()
