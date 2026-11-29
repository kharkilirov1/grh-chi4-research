import json, sys, mpmath as mp
mp.mp.dps=50
Z=[mp.mpf(z) for z in json.load(open('chi4_zeros_T400.json'))]
def load(path):
    d=json.load(open(path)); c=d['c']; v=[mp.mpf(x) for x in d['v']]
    L=mp.log(c); a=L/2; tn=[1]+[mp.sqrt(2)]*(len(v)-1)
    w=[v[n]*tn[n] for n in range(len(v))]; b=[2*mp.pi*n/L for n in range(len(v))]
    nv=mp.sqrt(sum(x*x for x in v))
    F=lambda z: 2*z*mp.sin(z*a)/mp.sqrt(L)*sum(w[n]/(z*z-b[n]**2) for n in range(len(v)))/nv
    fa=sum(w)/mp.sqrt(L)/nv
    return d,c,L,a,F,fa
if __name__=='__main__':
    K=int(sys.argv[1])
    for p in sys.argv[2:]:
        d,c,L,a,F,fa=load(p)
        ds=[abs(mp.diff(F,Z[k])) for k in range(K)]
        print(f"c={c} N={d['N']} eps={mp.nstr(mp.mpf(d['eps']),5)} f(a)={mp.nstr(fa,3)} d_k:", ' '.join(mp.nstr(x,6) for x in ds))
