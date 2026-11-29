import json, sys, mpmath as mp
mp.mp.dps=40
Z=[mp.mpf(z) for z in json.load(open('chi4_zeros_T400.json'))]
for path in sys.argv[1:]:
    d=json.load(open(path)); c=d['c']
    v=[mp.mpf(x) for x in d['v']]; L=mp.log(c); a=L/2; tn=[mp.mpf(1)]+[mp.sqrt(2)]*(len(v)-1)
    def fhat(z): return 2*z*mp.sin(z*a)/mp.sqrt(L)*sum(v[n]*tn[n]/(z*z-(2*mp.pi*n/L)**2) for n in range(len(v)))
    vals=[abs(fhat(g))**2 for g in Z]
    fa=sum(v[n]*tn[n] for n in range(len(v)))/mp.sqrt(L)
    eps=mp.mpf(d['eps'])
    # empirical: gamma^2 |fhat|^2 / (4 fa^2) should average 1/2 at large gamma
    hi=[ (g*g*x/(4*fa*fa)) for g,x in zip(Z,vals) if g>200]
    print(f'c={c} mean of gamma^2|fhat|^2/(4f(a)^2) over gamma>200: {mp.nstr(sum(hi)/len(hi),5)}')
    for T in (100,200,300,400):
        S=2*sum(x for g,x in zip(Z,vals) if g<T)
        tail=(2*fa**2/mp.pi)*(mp.log(4*T/(2*mp.pi))+1)/T
        print(f'   T={T}: S/eps={mp.nstr(S/eps,6)}  (S+tail)/eps={mp.nstr((S+tail)/eps,6)}')
