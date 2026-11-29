import sys,json,time
from pathlib import Path
import mpmath as mp
sys.path.insert(0,str(Path(__file__).resolve().parent));import analytic_engine as ae
sys.path.insert(0,str(Path(__file__).resolve().parents[2]));import rh_corrected_engine as ce
mp.mp.dps=60;q=4
chars=[0,1,0,-1]
def LF(z):
 s=mp.mpf('.5')+1j*z
 return (mp.mpf(q)/mp.pi)**((s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,chars)
gamma=mp.findroot(lambda z:mp.re(LF(z)),(mp.mpf('5.9'),mp.mpf('6.1')))
with Path(__file__).with_name('large_basis.jsonl').open('w') as f:
 for c in [6,10,14]:
  for N in [40,60,90]:
   start=time.monotonic();d=ae.assemble(c,N,q,60)
   g=lambda z:sum(x/(z-p) for x,p in zip(d['xi'],d['poles']))
   z=mp.findroot(g,(gamma-mp.mpf('.001'),gamma+mp.mpf('.001')))
   L=d['L'];w=2*mp.pi/L
   def si(x):return mp.sin(x)/x if x else mp.mpf(1)
   # Evaluation vector for the L2-normalized centered basis, including (-1)^n.
   ell=mp.matrix([mp.sqrt(L)*si(gamma*L/2)]+[(-1)**n*mp.sqrt(L/2)*(si((gamma+w*n)*L/2)+si((gamma-w*n)*L/2)) for n in range(1,N+1)])
   h=mp.lu_solve(d['Qev'],ell)
   hn=mp.sqrt(sum(abs(x)**2 for x in h))
   v=mp.matrix([d['xi'][N]]+[mp.sqrt(2)*d['xi'][N+n] for n in range(1,N+1)])
   orth=abs((ell.T*v)[0]-d['eps0']*(h.T*v)[0])
   row=dict(c=c,N=N,eps=str(d['eps0']),root_error=str(abs(z-gamma)),root_ratio=str(abs(z-gamma)/d['eps0']),dual_norm=str(hn),dual_pairing=str((h.T*v)[0]),identity_error=str(orth),seconds=time.monotonic()-start)
   f.write(json.dumps(row)+'\n');f.flush();print(json.dumps(row),flush=True)
