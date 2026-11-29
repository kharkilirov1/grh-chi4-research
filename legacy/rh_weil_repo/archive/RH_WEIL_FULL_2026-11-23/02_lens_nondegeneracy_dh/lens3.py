import json, mpmath as mp
mp.mp.dps=40
q=3; CH=[0,1,-1]
def Phi(t):
    t=abs(t); y=mp.e**(2*t)
    return 2*mp.e**(1.5*t)*sum(CH[n%3]*n*mp.e**(-mp.pi*n*n*y/q) for n in range(1,60))
def Xi(x):
    s=mp.mpf('0.5')+1j*x
    return mp.re(mp.power(q/mp.pi,(s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,CH))
den=2*mp.quad(lambda x: Xi(x)**2,mp.linspace(0,50,12)); kappa=mp.sqrt(2*mp.pi/den)
nPhi=mp.sqrt(2*mp.quad(lambda t: Phi(t)**2,[0,0.5,1,1.5,2.5]))
print('chi3 kappa',mp.nstr(kappa,10),'1/||Phi||',mp.nstr(1/nPhi,10))
G=lambda e: 1-e/2-mp.sqrt(1-e)
etas=[mp.mpf(x) for x in ('0.9','0.8','0.6','0.4','0.25')]
for p in ['q3min_c20_N86.json','q3min_c33_N147.json']:
    d=json.load(open(p)); c=d['c']; v=[mp.mpf(x) for x in d['v']]; N=len(v)-1
    L=mp.log(c); a=L/2; T=2*mp.pi*c/q; tn=[1]+[mp.sqrt(2)]*N; nv=mp.sqrt(sum(x*x for x in v))
    w=[v[n]*tn[n] for n in range(N+1)]; b=[2*mp.pi*n/L for n in range(N+1)]
    f=lambda t: sum(w[n]*(-1)**n*mp.cos(b[n]*t) for n in range(N+1))/mp.sqrt(L)/nv
    s0=mp.sign(f(0))
    A=[T*(G(e)+mp.log(s0*f(a+mp.log(e)/2)/(kappa*Phi(a+mp.log(e)/2)))/T) for e in etas]
    print(f'c={c}: log A =',' '.join(mp.nstr(x,4) for x in A),'  [chi4: 1.09 0.83 0.50 0.29 0.16 ; chi5: 0.66 0.50 0.30 0.17 0.096]')
D=[mp.log(2/(1+mp.sqrt(1-e))) for e in etas]
print('candidate D(eta)=log(2/(1+sqrt(1-eta))):',' '.join(mp.nstr(x,4) for x in D))
print('  (5/2)D [odd]:',' '.join(mp.nstr(2.5*x,4) for x in D),'   (3/2)D [even]:',' '.join(mp.nstr(1.5*x,4) for x in D))
