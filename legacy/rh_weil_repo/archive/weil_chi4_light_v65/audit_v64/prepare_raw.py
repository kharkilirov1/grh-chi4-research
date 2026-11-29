"""Prepare interval S,D for structured tests; no finite matrix allocated."""
import sys,time,json
from pathlib import Path
import mpmath as mp
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'cert_engine'))
from build_q import precompute_SD_iv
from iv_bridge import iv_to_scaled_pair
import argparse
p=argparse.ArgumentParser();p.add_argument('--c',default='61.0');p.add_argument('--N',type=int,required=True);p.add_argument('--sector',choices=['odd','even','full-even'],required=True);p.add_argument('--tau',default='0');a=p.parse_args()
mp.mp.dps=mp.iv.dps=180;iv=mp.iv;P=700
code={'odd':0,'even':1,'full-even':2}[a.sector]
t=time.monotonic();S,D=precompute_SD_iv(a.c,a.N,a.N,65)
path=HERE/f'raw_{a.c}_{a.sector}_{a.N}.input'
def put(f,seq):f.write(' '.join(f'{l} {h}' for l,h in (iv_to_scaled_pair(z,P) for z in seq))+'\n')
with path.open('w') as f:
 f.write(f'{a.N} 0 {a.N} 0 {P} {code}\n');put(f,[2/iv.pi,iv.sqrt(2)/iv.pi,iv.mpf(a.tau),iv.mpf(1),iv.mpf(0)]);put(f,S);put(f,D)
print(json.dumps(dict(path=str(path),elapsed=time.monotonic()-t,N=a.N,c=a.c,sector=a.sector)),flush=True)
