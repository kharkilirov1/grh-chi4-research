# Check of conditional bound (GRH):  dist <= lambda0*(sqrt2*a + 1/delta_k)/vhat'(gamma_k)^2   (first-order, o(1) dropped)
import json, sys, mpmath as mp
mp.mp.dps=50
Zp=[mp.mpf(z) for z in json.load(open('chi4_zeros_T400.json'))]
allz=sorted([-z for z in Zp]+Zp)
for path in sys.argv[1:]:
    d=json.load(open(path)); c=d['c']
    v=[mp.mpf(x) for x in d['v']]; L=mp.log(c); a=L/2; tn=[mp.mpf(1)]+[mp.sqrt(2)]*(len(v)-1)
    w=[v[n]*tn[n] for n in range(len(v))]; b=[2*mp.pi*n/L for n in range(len(v))]
    F=lambda z: 2*z*mp.sin(z*a)/mp.sqrt(L)*sum(w[n]/(z*z-b[n]**2) for n in range(len(v)))
    eps=mp.mpf(d['eps']); print(f'c={c}  lambda0={mp.nstr(eps,4)}  a={mp.nstr(a,4)}')
    for k,g in enumerate(Zp[:10]):
        r=mp.findroot(F,g); der=mp.diff(F,g)
        dk=min(abs(x-g) for x in allz if x!=g)
        bound=eps*(mp.sqrt(2)*a+1/dk)/der**2
        act=abs(r-g)
        print(f'  k={k+1:2d} gamma={mp.nstr(g,8):>10} |vhat\'|={mp.nstr(abs(der),3):>9}  actual={mp.nstr(act,3):>9}  bound={mp.nstr(bound,3):>9}  bound/actual={mp.nstr(bound/act,3)}')
