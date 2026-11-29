#!/usr/bin/env python3
"""Artifact integrity and already-computed residual checks; no large recomputation."""
import sys
sys.dont_write_bytecode=True
import hashlib,json
from pathlib import Path
import mpmath as mp
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    originals=json.loads((HERE/'imported_sources.json').read_text())
    for r in originals:
        assert sha(ROOT/r['source'])==r['source_sha256'],'Earlier round source changed'
        assert sha(HERE/r['name'])==r['copied_sha256'],'Copied numerical kernel changed'
    total_vectors=0;total_coefficients=0;max_residual=0;max_rss=0;levels={}
    for family,count in [('dyadic',14),('ratio3',9)]:
        paths=sorted((HERE/family).glob('level_*.json'));assert len(paths)==count
        for k,p in enumerate(paths):
            r=json.loads(p.read_text());assert r['k']==k and not r['grh_proved'] and r['strict_upper_bitwise_preserved']
            assert r['N']==(3*2**k if family=='dyadic' else 3**(k+1))
            assert len(r['coefficients'])==(6 if family=='dyadic' else 2)
            d,e,h=[np.longdouble(r[key]) for key in ['delta','epsilon','eta']]
            assert d>0 and e>0 and d*e>h*h
            for key,values in r['coefficients'].items():
                assert len(values)==r['N'] and np.all(np.isfinite(np.array(values,dtype=np.longdouble)))
                total_vectors+=1;total_coefficients+=len(values)
            for name,digest in r['source_sha256'].items():assert sha(HERE/name)==digest
            final=max(float(v) for v in r['residuals'][-1]['maximum_absolute_by_rhs'])
            assert final<1e-14;max_residual=max(max_residual,final);max_rss=max(max_rss,r['peak_parent_rss_kib'])
            levels[(family,k)]=r
    mp.mp.dps=80;increments=[]
    paths=sorted((HERE/'coefficients').glob('increment*.json'));assert len(paths)==8
    for k,p in zip(range(3,11),paths):
        d=json.loads(p.read_text());assert d['k']==k and not d['grh_proved']
        a=levels[('dyadic',k)];b=levels[('dyadic',k+1)]
        c=np.array(b['coefficients']['projection_H12'],dtype=np.longdouble)
        c[1::2]-=np.array(a['coefficients']['projection_H12'],dtype=np.longdouble)
        assert np.array_equal(c,np.array(d['coefficients'],dtype=np.longdouble))
        weighted=mp.pi/4*mp.fsum(mp.mpf(v)*(i+1)/len(c) for i,v in enumerate(d['coefficients']))
        difference=abs(weighted-mp.mpf(d['checks']['b_dot_c']))
        assert difference<mp.mpf('1e-12')
        assert abs(float(d['checks']['norm2_minus_epsilon_drop']))<1e-13
        increments.append({'k':k,'saved_coefficients_equal_fine_minus_embedded_coarse':True,
            '80digit_weighted_mean_difference_from_saved_longdouble':mp.nstr(difference,30)})
    mpdata=json.loads((HERE/'high_precision_coefficient_control.json').read_text())
    assert mp.mpf(mpdata['max_round2_longdouble_coefficient_difference_from_120dps'])<mp.mpf('1e-12')
    s=json.loads((HERE/'scaling_twins_summary.json').read_text())
    for label in ['lambda_9_10_longdouble','lambda_1_3_longdouble']:
        assert s['counts'][label+'/working_longdouble_identity']['comparisons']==14
    triple=json.loads((HERE/'ratio3_summary.json').read_text())
    assert len(triple['steps'])==8 and triple['maximum_gamma_index']==7 and triple['gamma8_available'] is False
    result={'status':'PASSED numerical/artifact checks; not a proof of exact integral error bounds',
        'grh_proved':False,'level_count':23,'projection_vector_count':total_vectors,
        'projection_coefficient_count':total_coefficients,'increment_count':8,
        'maximum_final_system_residual':max_residual,'maximum_parent_RSS_GiB':max_rss/2**20,
        'imported_originals_unchanged':True,'level_source_hashes_verified':True,
        'increment_checks':increments,'source_sha256':sha(Path(__file__))}
    (HERE/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
