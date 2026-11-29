import sys; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','00_original_package','RH_PRO_PACKAGE','rh_followup','spectral'))
import analytic_engine as ae, mpmath as mp, numpy as np, os, json
c,N,dps=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
d=ae.assemble(c,N,4,dps); Qm=d['Qev']; E,V=mp.eigsy(Qm)
L=float(mp.log(c)); a=L/2; T=np.pi*c/2
# Xi on grid (cached)
X=150.0; M=6001; xs=np.linspace(0,X,M)
cache='xi_grid.npy'
if os.path.exists(cache): XI=np.load(cache)
else:
    mp.mp.dps=25
    def Xi(x):
        s=mp.mpf('0.5')+1j*x
        return float(mp.re(mp.power(4/mp.pi,(s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,[0,1,0,-1])))
    XI=np.array([Xi(x) for x in xs]); np.save(cache,XI)
sw=np.ones(M); sw[1:-1:2]=4; sw[2:-1:2]=2; sw*= (xs[1]-xs[0])/3   # Simpson weights
gx,gw=np.polynomial.legendre.leggauss(700); us=a/2*(gx+1); uw=a/2*gw
tn=np.array([1.0]+[np.sqrt(2)]*N); n=np.arange(N+1)
B=(tn[:,None]*((-1.0)**n)[:,None]*np.cos(np.outer(2*np.pi*n/L,us))/np.sqrt(L))   # (N+1) x 700
kappa=1.22579200467
def energy(h):
    F=XI*h
    w=(1/np.pi)*(np.cos(np.outer(us,xs))@(sw*F))      # w(u) = (1/pi) int_0^X Xi h cos(xu)
    cf=2*(B@(uw*w)); cf=cf/np.linalg.norm(cf)
    cm=mp.matrix([mp.mpf(float(x)) for x in cf])
    return (cm.T*Qm*cm)[0], w[-1]
mp.mp.dps=40
xi_=np.minimum(xs/T,2.0)
psi=(xi_/2)*np.arcsin(xi_/2)+np.sqrt(np.maximum(1-xi_**2/4,0))-1
hs={'Gaussian exp(x^2/8T)':np.exp(np.minimum(xs,2*T)**2/(8*T)),
    'Legendre exp(T psi(x/T)), cut |x|<=2T':np.where(xs<=2*T,np.exp(T*psi),0.0),
    'Legendre, flat beyond 2T':np.exp(T*psi)}
print(f'c={c} N={N}: lambda0={mp.nstr(E[0],4)} lambda1={mp.nstr(E[1],4)}  e^(-2T)={np.exp(-2*T):.3g}')
for k,h in hs.items():
    e,wa=energy(h); print(f'   {k:46s} E={mp.nstr(e,4):>10}  E/lambda0={mp.nstr(e/E[0],4):>10}  E/lambda1={mp.nstr(e/E[1],4):>10}',flush=True)
