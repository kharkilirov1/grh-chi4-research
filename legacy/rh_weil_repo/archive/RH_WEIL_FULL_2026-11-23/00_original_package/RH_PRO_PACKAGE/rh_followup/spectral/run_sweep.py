"""Convergence checks for corrected localized Weil ground state.
Does not use known zeros during matrix construction. Ground truth only for evaluation.
"""
import sys,json,time,argparse
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT));import rh_corrected_engine as ce
ce.configure(ROOT/'rh_audit_input/rh-weil-project')
from chimod import assemble_chi
from chi3mod import assemble_chi3
p=argparse.ArgumentParser();p.add_argument('--q',type=int,default=4);p.add_argument('--dps',type=int,default=60);p.add_argument('--cs',default='6,8,10,12,14');p.add_argument('--bands',default='30,45,60,80');a=p.parse_args()
mp.mp.dps=a.dps
q=a.q
chars=[0,1,0,-1] if q==4 else [0,1,-1]
def LF(z):
 s=mp.mpf('.5')+1j*z
 return (mp.mpf(q)/mp.pi)**((s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,chars)
gamma=mp.findroot(lambda z:mp.re(LF(z)),(mp.mpf('5.9'),mp.mpf('6.1')) if q==4 else (mp.mpf('8'),mp.mpf('8.1')))
file=Path(__file__).with_name(f'q{q}_dps{a.dps}.jsonl')
with file.open('w') as f:
 for c in map(int,a.cs.split(',')):
  for band in map(int,a.bands.split(',')):
   start=time.monotonic();d=ce.assemble_character(c,band,q,a.dps)
   # Secular-root equation, same non-lattice roots as the centered transform.
   g=lambda z:sum(x/(z-pole) for x,pole in zip(d['xi'],d['poles']))
   z=mp.findroot(g,(gamma-mp.mpf('0.001'),gamma+mp.mpf('0.001')),solver='secant')
   # Ground residual evaluated exactly at reference node, normalized at z0=2.
   F=lambda z:ce.centered_transform(z,d)
   leakage=abs(F(gamma)/F(mp.mpf(2)))
   row=dict(q=q,c=c,band=band,N=(len(d['xi'])-1)//2,dps=a.dps,
    eps=str(d['eps0']),eps_raw=str(d['eps0_raw']),root=str(z),gamma=str(gamma),
    root_error=str(abs(z-gamma)),signed_error=str(z-gamma),leakage=str(leakage),
    root_residual=str(abs(g(z))),seconds=time.monotonic()-start)
   f.write(json.dumps(row)+'\n');f.flush()
   print(json.dumps(row),flush=True)
