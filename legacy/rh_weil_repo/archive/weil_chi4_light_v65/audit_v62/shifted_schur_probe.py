"""Tests of a sufficient shifted Schur inequality. FAIL is not Q indefiniteness.
The partial-coupling test with mu=4 is intentionally optimistic: actual tail mu<4.
If even that comparison matrix is indefinite, scalar-tail Schur cannot pass at this N.
"""
import sys,time,json,re
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import mpmath as mp
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'cert_engine'))
import build_q as b, iv_bridge as v

def job(sec):
    mp.mp.dps=100;mp.iv.dps=100
    c='27.7'; N=300; Z=600; Zmom=700; KT=32; P=400
    shift=mp.iv.mpf('3.46e-30'); S,D=b.precompute_SD_iv(c,Zmom,N,45)
    comp=b.assemble_qred_components_iv(c,sec,N,Z,Zmom,mp.iv.mpf(1)-shift,KT=KT,eta='0.01',S=S,D=D)
    A,B,V,G=[comp[k] for k in ['Q_unred','B_exact','V','M_gram']]
    factors=[mp.iv.mpf(N)**(2*k) for k in range(KT)]+[mp.iv.mpf(N)**(2*k+1) for k in range(KT)]
    for i in range(len(V)):
        for k in range(2*KT): V[i][k]/=factors[k]
    for k in range(2*KT):
        for l in range(2*KT): G[k][l]*=factors[k]*factors[l]
    if sec=='even': A=[r[1:] for r in A[1:]]; B=B[1:]; V=V[1:]
    for i in range(len(A)): A[i][i]-=shift
    # actual tail mu is <= diagonal at n=322, computed separately
    _,Dt=b.precompute_SD_iv(c,322,322,45)
    diag=(Dt[322]+(-1 if sec=='odd' else 1)*S[322]/(mp.iv.pi*322))
    assert diag.b < 4
    rows=[]
    for mu,partial in [('4',True),('4',False),('0.25' if sec=='odd' else '1.82',False),('8',False)]:
        mul=(mp.iv.mpf(1)-shift)/(mp.iv.mpf(mu)-shift)
        row={'sector':sec,'c':c,'N_mid':N,'shift':'3.46e-30','mu_assumed':mu,'partial_B_only':partial,'even_restriction':'constant mode removed' if sec=='even' else None}
        try:
            res=v.run_qred_c_engine(A,B,[[] for _ in V] if partial else V,[] if partial else G,comp['inv_mu']*mul,mp.iv.mpf(0) if partial else comp['coeff_tay']*mul,mp.iv.mpf(0) if partial else comp['rem_diag']*mul,P=P,scratch_dir=str(HERE))
            row['status']='COMPARISON_PD';row['conditional']=True
            row['inv_frob_interval']=str(res['inv_frob_sq'])
        except Exception as e:
            row['status']='FAIL';row['error']=str(e); m=re.search(r'not_pd row (\d+) diag (-?\d+) (-?\d+)',str(e))
            if m:
                k,l,h=map(int,m.groups());row.update(failed_row=k,pivot_lo_num=str(l),pivot_hi_num=str(h),pivot_den_power2=P,pivot_strictly_negative=h<0,pivot_hi_display=mp.nstr(mp.mpf(h)/2**P,18))
        rows.append(row);print(sec,mu,partial,row['status'],row.get('pivot_hi_display',''),flush=True)
    return {'sector':sec,'tail_diagonal_n322':str(diag),'tail_mu_strictly_below_4':True,'results':rows}
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=2) as ex: rows=list(ex.map(job,['odd','even']))
    (HERE/'shifted_schur_probe.json').write_text(json.dumps({'warning':'Negative pivot concerns a comparison matrix only, not the spectrum of Q. Even restriction is a sufficient test for lambda1.', 'results':rows},indent=2)+'\n')
