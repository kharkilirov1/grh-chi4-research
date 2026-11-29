"""Prepare the full extended-prefix comparison, skipping a dense X witness.
Uses only previously certified mu (tail index <= M). Drop far Gram columns
with rigorously bounded small squared norm, replacing them by scalar rho I.
"""
import argparse,sys,json,time
from pathlib import Path
import mpmath as mp
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path[:0]=[str(ROOT/'cert_engine'),str(ROOT/'audit_v62')]
from build_q import precompute_SD_iv
from iv_bridge import iv_to_scaled_pair
from residual_moments import far_factor
p=argparse.ArgumentParser();p.add_argument('--c',default='27.7');p.add_argument('--sector',choices=['even','odd','full-even'],required=True);p.add_argument('--K',type=int,default=0);p.add_argument('--KT',type=int,default=36);p.add_argument('--tau',default='3.46e-30');p.add_argument('--drop',default='1e-55');p.add_argument('--Zratio',type=int,default=2);a=p.parse_args();assert a.Zratio>=2
mp.mp.dps=mp.iv.dps=180;iv=mp.iv;P=700
sec=a.sector;odd=sec=='odd';first=0 if sec=='full-even' else 1;code=0 if odd else 2 if first==0 else 1
rec=next(r for r in json.loads((ROOT/'audit_v62/tail_mu_direct.json').read_text())['results'] if r['c']==a.c and r['sector']==('odd' if odd else 'even'))
N=rec['N_mid'];M=N+a.K;Z=a.Zratio*M;mu=iv.mpf(rec['mu_num'])/rec['mu_den'];tau=iv.mpf(a.tau)
t=time.monotonic();S,D=precompute_SD_iv(a.c,Z,M,65);print('SD ready',time.monotonic()-t,flush=True)
U,rho=far_factor(a.c,sec,M,Z,a.KT,S,first,P);print('factor ready',time.monotonic()-t,flush=True)
# Rigorous trace bound for discarded columns; dropping no column is also valid.
keep=[];drop=iv.mpf(0);r0=len(U[0]);threshold=iv.mpf(a.drop)
for k in range(r0):
 v=sum(abs(row[k])**2 for row in U)
 if v.b<=threshold.a:drop+=iv.mpf(v.b)
 else:keep.append(k)
rho+=drop;path=HERE/f'comparison_{a.c}_{sec}_K{a.K}_KT{a.KT}.input'
def put(f,seq):f.write(' '.join(f'{l} {h}' for l,h in (iv_to_scaled_pair(z,P) for z in seq))+'\n')
with path.open('w') as f:
 f.write(f'{M} 0 {Z} {len(keep)} {P} {code}\n');put(f,[2/iv.pi,iv.sqrt(2)/iv.pi,tau,mu,rho]);put(f,S);put(f,D)
 for row in U:put(f,[row[k] for k in keep])
print(json.dumps(dict(path=str(path),elapsed=time.monotonic()-t,Ncert=N,M=M,Z=Z,mu_num=rec['mu_num'],mu_den=rec['mu_den'],R_original=r0,R_kept=len(keep),drop_trace_upper=str(drop.b),rho_upper=str(rho.b))),flush=True)
