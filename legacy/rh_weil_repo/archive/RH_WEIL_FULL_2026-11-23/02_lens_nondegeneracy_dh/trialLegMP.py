import sys; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','00_original_package','RH_PRO_PACKAGE','rh_followup','spectral'))
import analytic_engine as ae, mpmath as mp, numpy as np
c,N,dps,NX,NU=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5])
d=ae.assemble(c,N,4,dps); Qm=d['Qev']; E,V=mp.eigsy(Qm)
mp.mp.dps=dps
L=mp.log(c); a=L/2; T=mp.pi*c/2; tn=[mp.mpf(1)]+[mp.sqrt(2)]*N
def gl(n,lo,hi):
    x,w=mp.gauss_quadrature(n,'legendre') if hasattr(mp,'gauss_quadrature') else (None,None)
    return x,w
# Gauss-Legendre nodes via numpy seeds refined in mp (Newton on P_n)
def glmp(n,lo,hi):
    xs,ws=np.polynomial.legendre.leggauss(n); X=[];W=[]
    for x0 in xs:
        x=mp.mpf(x0)
        for _ in range(4):
            p=mp.legendre(n,x); dp=n*(x*p-mp.legendre(n-1,x))/(x*x-1); x-=p/dp
        p=mp.legendre(n,x); dp=n*(x*p-mp.legendre(n-1,x))/(x*x-1)
        X.append((hi-lo)/2*x+(hi+lo)/2); W.append((hi-lo)/2*2/((1-x*x)*dp*dp))
    return X,W
xs,xw=glmp(NX,mp.mpf(0),2*T)
us,uw=glmp(NU,mp.mpf(0),a)
def Xi(x):
    s=mp.mpf('0.5')+1j*x
    return mp.re(mp.power(4/mp.pi,(s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,[0,1,0,-1]))
XI=[Xi(x) for x in xs]
def psi(x):
    z=x/T; return (z/2)*mp.asin(z/2)+mp.sqrt(1-z*z/4)-1
H={'Gaussian':[mp.e**(x*x/(8*T)) for x in xs],'Legendre':[mp.e**(T*psi(x)) for x in xs]}
COSU=[[mp.cos(x*u) for x in xs] for u in us]
B=[[tn[n]*(-1)**n*mp.cos(2*mp.pi*n*u/L)/mp.sqrt(L) for u in us] for n in range(N+1)]
print(f'c={c} N={N} dps={dps}: lambda0={mp.nstr(E[0],5)} lambda1={mp.nstr(E[1],5)}',flush=True)
for k,h in H.items():
    F=[w*X*hh for w,X,hh in zip(xw,XI,h)]
    wu=[mp.fsum(f*cs for f,cs in zip(F,row))/mp.pi for row in COSU]
    cf=mp.matrix([2*mp.fsum(uw[j]*wu[j]*B[n][j] for j in range(NU)) for n in range(N+1)])
    nr=(cf.T*cf)[0]; e=(cf.T*Qm*cf)[0]/nr
    print(f'   {k:9s} E={mp.nstr(e,5):>11}  E/lambda0={mp.nstr(e/E[0],5):>11}  E/lambda1={mp.nstr(e/E[1],5)}',flush=True)
