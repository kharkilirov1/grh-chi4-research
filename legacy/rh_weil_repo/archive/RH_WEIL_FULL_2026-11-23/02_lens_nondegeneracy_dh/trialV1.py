import sys; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','00_original_package','RH_PRO_PACKAGE','rh_followup','spectral')); sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import analytic_engine as ae, mpmath as mp
from profile import Phi, kappa
c,N,dps=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
d=ae.assemble(c,N,4,dps); Qm=d['Qev']; E,V=mp.eigsy(Qm)
mp.mp.dps=40
L=mp.log(c); a=L/2; T=mp.pi*c/2; tn=[1]+[mp.sqrt(2)]*N
G=lambda e: 1-e/2-mp.sqrt(1-e)
nodes,weights=zip(*[(x,w) for x,w in zip(*[list(z) for z in mp.gauss_legendre_nodes(400)])]) if False else (None,None)
# Gauss-Legendre on [0,a] (functions even) via mpmath quad with fixed degree
GLx,GLw=None,None
def _gl(n):
    import numpy as np
    x,w=np.polynomial.legendre.leggauss(n)
    return [mp.mpf(xx) for xx in x],[mp.mpf(ww) for ww in w]
_X,_W=_gl(700)
TS=[a/2*(x+1) for x in _X]; WS=[a/2*w for w in _W]
COS=[[tn[n]*(-1)**n*mp.cos(2*mp.pi*n*t/L)/mp.sqrt(L) for t in TS] for n in range(N+1)]
PHI=[Phi(t) for t in TS]
def coeffs(f):
    fv=[f(t,ph) for t,ph in zip(TS,PHI)]
    return mp.matrix([2*mp.fsum(w*fx*cs for w,fx,cs in zip(WS,fv,COS[n])) for n in range(N+1)])
def energy(f):
    cf=coeffs(f); nrm=(cf.T*cf)[0]; return (cf.T*Qm*cf)[0]/nrm
trials={
 'hard  kappa*Phi_a': lambda t,ph: kappa*ph,
 'G profile, A=1': lambda t,ph: kappa*ph*mp.exp(-T*G(min(mp.e**(2*(abs(t)-a)),1))),
 'G profile, A=(1-eta)^(-1/2) capped': lambda t,ph: kappa*ph*mp.exp(-T*G(min(mp.e**(2*(abs(t)-a)),1)))*min(1/mp.sqrt(1-min(mp.e**(2*(abs(t)-a)),1-1/T)),mp.sqrt(T)),
 'Gaussian only (eta^2/8)': lambda t,ph: kappa*ph*mp.exp(-T*mp.e**(4*(abs(t)-a))/8),
}
print(f'c={c} N={N}: lambda0={mp.nstr(E[0],4)} lambda1={mp.nstr(E[1],4)}  e^(-2T)={mp.nstr(mp.e**(-2*T),3)}  e^(-T)={mp.nstr(mp.e**(-T),3)}')
for k,f in trials.items():
    e=energy(f); print(f'   {k:38s} E={mp.nstr(e,4):>10}  E/lambda0={mp.nstr(e/E[0],4):>10}  E/lambda1={mp.nstr(e/E[1],4)}',flush=True)
