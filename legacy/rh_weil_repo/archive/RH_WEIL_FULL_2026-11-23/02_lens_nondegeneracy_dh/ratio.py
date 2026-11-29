import sys
import json, sys, glob, mpmath as mp
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from meas import load, Z
mp.mp.dps=40
def Xi(x):
    s=mp.mpf('0.5')+1j*x
    return mp.re(mp.power(4/mp.pi,(s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,[0,1,0,-1]))
K=8
Xp=[abs(mp.diff(Xi,Z[k])) for k in range(K)]
print('|Xi\'(gamma_k)|:', ' '.join(mp.nstr(x,4) for x in Xp))
files=sorted(glob.glob('min_c*_N*.json'), key=lambda p:(int(p.split('_c')[1].split('_')[0]), -int(p.split('_N')[1].split('.')[0])))
seen=set()
for p in files:
    d,c,L,a,F,fa=load(p)
    if c in seen: continue
    seen.add(c)
    dk=[abs(mp.diff(F,Z[k])) for k in range(K)]
    R=[F(x)/Xi(x) for x in (mp.mpf("0.001"),2,4)]
    print(f"c={c:2d} L={mp.nstr(L,4)} sqrtL*d1={mp.nstr(mp.sqrt(L)*dk[0],5)}  d_k/|Xi'|:", ' '.join(mp.nstr(dk[k]/Xp[k],4) for k in range(K)), ' R(0,2,4)=',' '.join(mp.nstr(r,4) for r in R),flush=True)
