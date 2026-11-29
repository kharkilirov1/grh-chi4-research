"""Reuse a V6.3 input. Re-certify the scalar tail bound at the *extended*
cutoff using the original integer Schur witness; drop tiny Gram columns with
an explicit trace correction. Output is for displacement_iv comparison mode.
"""
import gzip,sys,json
from pathlib import Path
import mpmath as mp
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
sys.path[:0]=[str(ROOT/'cert_engine'),str(ROOT/'audit_v62')]
from direct_tail import schur,lb,floor6,NODES
from iv_bridge import iv_to_scaled_pair
mp.mp.dps=mp.iv.dps=180;iv=mp.iv
c='27.7';sec='odd';source=ROOT/'audit_v62/residual_27.7_odd_K512_corr.input.gz'
records=json.loads((ROOT/'audit_v62/tail_mu_direct.json').read_text())['results'];rec=next(r for r in records if r['c']==c and r['sector']==sec)
b,_=schur(c,np.load(ROOT/'audit_v62/tail_weights.npz',allow_pickle=False)[f'w{NODES.index(c)}']);assert b==rec['B_w_num']
with gzip.open(source,'rt') as f:
 N,K,Z,R,P,code=map(int,f.readline().split());M=N+K;const=list(map(int,f.readline().split()));S=f.readline();D=f.readline();
 for _ in range(K):f.readline()
 U=[list(map(int,l.split())) for l in f]
assert len(U)==M and len(U[0])==2*R
mu=floor6(lb(c,M,b,sec));assert mu>=rec['mu_num'];const[6:8]=iv_to_scaled_pair(iv.mpf(mu)/10**6,P)
# integer trace upper bound at scale 2^P: no floating point decision.
trace=[sum(max(abs(row[2*k]),abs(row[2*k+1]))**2 for row in U) for k in range(R)]
keep=[k for k in range(R) if trace[k]*10**55>2**(2*P)]
drop=sum(trace[k] for k in range(R) if k not in keep);rhoadd=(drop+2**P-1)//2**P
const[8]+=rhoadd;const[9]+=rhoadd
path=HERE/'comparison_27.7_odd_K512_refined_mu.input'
with path.open('w') as f:
 f.write(f'{M} 0 {Z} {len(keep)} {P} {code}\n');f.write(' '.join(map(str,const))+'\n');f.write(S);f.write(D)
 for row in U:f.write(' '.join(str(row[2*k+j]) for k in keep for j in (0,1))+'\n')
obj=dict(c=c,sector=sec,N_cert=N,M=M,Z=Z,old_mu_num=rec['mu_num'],new_mu_num=mu,mu_den=10**6,B_w_num=b,R_kept=len(keep),rhoadd_num=str(rhoadd),P=P,input=path.name)
(HERE/'refined_mu_27.7_odd_K512.json').write_text(json.dumps(obj,indent=2)+'\n');print(json.dumps(obj))
