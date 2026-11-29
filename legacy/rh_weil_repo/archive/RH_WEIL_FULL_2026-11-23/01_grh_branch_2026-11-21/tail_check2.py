import json, sys, mpmath as mp
mp.mp.dps=30
Z=[mp.mpf(z) for z in json.load(open('chi4_zeros_T400.json'))]
for path in sys.argv[1:]:
    d=json.load(open(path)); c=d['c']
    v=[mp.mpf(x) for x in d['v']]; L=mp.log(c); a=L/2; tn=[mp.mpf(1)]+[mp.sqrt(2)]*(len(v)-1)
    w=[v[n]*tn[n] for n in range(len(v))]; b=[2*mp.pi*n/L for n in range(len(v))]
    def fhat(z): return 2*z*mp.sin(z*a)/mp.sqrt(L)*sum(w[n]/(z*z-b[n]**2) for n in range(len(v)))
    fa=sum(w)/mp.sqrt(L); eps=mp.mpf(d['eps'])
    dens=lambda g: mp.log(4*g/(2*mp.pi))/(2*mp.pi)
    Tbig=mp.mpf(40000)
    def tail(T):
        pts=[T]+[T+k*mp.pi/a for k in range(1,int((Tbig-T)*a/mp.pi)+1,40)]+[Tbig]
        I=mp.quad(lambda g: dens(g)*abs(fhat(g))**2, pts)
        return 2*(I+(2*fa**2/mp.pi)*(mp.log(4*Tbig/(2*mp.pi))+1)/Tbig)
    vals=[abs(fhat(g))**2 for g in Z]
    for T in (200,300,400):
        S=2*sum(x for g,x in zip(Z,vals) if g<T)
        print(f'c={c} T={T}: S/eps={mp.nstr(S/eps,6)}  (S+integral tail)/eps={mp.nstr((S+tail(mp.mpf(T)))/eps,6)}',flush=True)
