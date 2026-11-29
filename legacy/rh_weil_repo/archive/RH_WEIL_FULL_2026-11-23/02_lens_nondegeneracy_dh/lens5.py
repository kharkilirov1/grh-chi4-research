import sys, json, glob, mpmath as mp
mp.mp.dps=40
q=5; CH=[0,1,-1,-1,1]
def Xi(x):
    s=mp.mpf('0.5')+1j*x
    return mp.re(mp.power(q/mp.pi,s/2)*mp.gamma(s/2)*mp.dirichlet(s,CH))
def Phi(t):   # Phi_hat = Xi for even chi: Phi(u)=2 e^{u/2} theta(e^{2u}), theta(y)=sum chi(n) e^{-pi n^2 y/q}
    t=abs(t); y=mp.e**(2*t)
    return 2*mp.e**(t/2)*sum(CH[n%5]*mp.e**(-mp.pi*n*n*y/q) for n in range(1,60))
den=2*mp.quad(lambda x: Xi(x)**2,mp.linspace(0,50,12)); num=2*mp.quad(lambda x: x*x*Xi(x)**2,mp.linspace(0,50,12))
kappa=mp.sqrt(2*mp.pi/den); m1=num/den
# consistency: kappa = 1/||Phi||
nPhi=mp.sqrt(2*mp.quad(lambda t: Phi(t)**2,[0,0.5,1,1.5,2.5]))
print(f'chi5: kappa={mp.nstr(kappa,10)}  1/||Phi||={mp.nstr(1/nPhi,10)}  <x^2>={mp.nstr(m1,8)}')
G=lambda e: 1-e/2-mp.sqrt(1-e)
etas=[mp.mpf(x) for x in ('0.9','0.8','0.6','0.4','0.25')]
xs=[mp.mpf(x) for x in ('0.5','2','4','8','14.5','20')]
for p in sorted(glob.glob('q5min_c*_N*.json'),key=lambda p:int(p.split('_c')[1].split('_')[0])):
    d=json.load(open(p)); c=d['c']; v=[mp.mpf(x) for x in d['v']]; N=len(v)-1
    if c<14: continue
    L=mp.log(c); a=L/2; T=2*mp.pi*c/q; tn=[1]+[mp.sqrt(2)]*N; nv=mp.sqrt(sum(x*x for x in v))
    w=[v[n]*tn[n] for n in range(N+1)]; b=[2*mp.pi*n/L for n in range(N+1)]
    F=lambda z: 2*z*mp.sin(z*a)/mp.sqrt(L)*sum(w[n]/(z*z-b[n]**2) for n in range(N+1))/nv
    f=lambda t: sum(w[n]*(-1)**n*mp.cos(b[n]*t) for n in range(N+1))/mp.sqrt(L)/nv
    s0=mp.sign(F(mp.mpf('0.5')))
    gauss=[c*mp.log(s0*F(x)/(kappa*Xi(x))) for x in xs]
    pred=[(x*x-m1)*q/(16*mp.pi) for x in xs]
    A=[T*(G(e)-(-mp.log(s0*f(a+mp.log(e)/2)/(kappa*Phi(a+mp.log(e)/2)))/T)) for e in etas]
    cross=2*mp.quad(lambda x: s0*F(x)*kappa*Xi(x),mp.linspace(0,45,46))/(2*mp.pi)
    print(f"c={c} N={N} lambda0={mp.nstr(mp.mpf(d['eps']),4)} lam1/lam0={mp.nstr(mp.mpf(d['lam1'])/mp.mpf(d['eps']),4)} =({mp.nstr(mp.mpf(d['lam1'])/mp.mpf(d['eps'])/T**4,4)} T^4)  eta_c={mp.nstr(mp.sqrt(max(2-2*cross,0)),4)}")
    print('   Gauss c*log(R/k):',' '.join(mp.nstr(g,4) for g in gauss),'\n   pred q/(16pi):   ',' '.join(mp.nstr(g,4) for g in pred))
    print('   log A(eta) at eta=.9,.8,.6,.4,.25:',' '.join(mp.nstr(x,4) for x in A),'   [chi4: 1.09 0.83 0.50 0.29 0.16]',flush=True)
