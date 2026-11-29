"""Optimistic scalar-tail Schur test, omitting all couplings above Z.
A negative pivot at mu>actual maximum proves failure of this scalar approach.
"""
import sys,json,re,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import mpmath as mp
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'cert_engine'))
import build_q as b, iv_bridge as v

def job(sec):
 mp.mp.dps=100;mp.iv.dps=100;c='27.7';N=300;Z=1200;P=400;shift=mp.iv.mpf('3.46e-30');pi=mp.iv.pi
 S,D=b.precompute_SD_iv(c,Z,N,45); A=b.build_odd_matrix_iv(S,D,N) if sec=='odd' else [r[1:] for r in b.build_even_matrix_iv(S,D,N)[1:]]
 for i in range(N): A[i][i]-=shift
 B=[]
 for m in range(1,N+1):
  B.append([-2*(-1 if (n-m)&1 else 1)*(n*S[m]-m*S[n] if sec=='odd' else m*S[m]-n*S[n])/(pi*(n*n-m*m)) for n in range(N+1,Z+1)])
 rows=[]
 for z in [600,900,1200]:
  for mu in (['1.1','4'] if sec=='odd' else ['1.82','4']):
   row={'sector':sec,'c':c,'N_mid':N,'Z':z,'shift':'3.46e-30','mu_assumed':mu}
   try:
    r=v.run_qred_c_engine(A,[r[:z-N] for r in B],[[] for _ in range(N)],[],1/(mp.iv.mpf(mu)-shift),mp.iv.mpf(0),mp.iv.mpf(0),P=P,scratch_dir=str(HERE));row['status']='OPTIMISTIC_PD';row['inv_frob_interval']=str(r['inv_frob_sq'])
   except Exception as e:
    row['status']='FAIL';row['error']=str(e);m=re.search(r'not_pd row (\d+) diag (-?\d+) (-?\d+)',str(e))
    if m:
     k,l,h=map(int,m.groups());row.update(failed_row=k,pivot_hi_num=str(h),pivot_den_power2=P,pivot_strictly_negative=h<0,pivot_hi_display=mp.nstr(mp.mpf(h)/2**P,18))
   rows.append(row);print(sec,z,mu,row['status'],row.get('pivot_hi_display',''),flush=True)
 return rows
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=2) as ex: rows=list(ex.map(job,['odd','even']))
 (HERE/'partial_coupling_probe.json').write_text(json.dumps({'warning':'All couplings above Z omitted; PASS is not a certificate.', 'results':sum(rows,[])},indent=2)+'\n')
