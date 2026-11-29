import json, sys, mpmath as mp
mp.mp.dps = 40
def chi4_zeros(T):
    # Hardy-type real function for L(s,chi_-4): Z(t)=exp(i*theta) L(1/2+it), theta = arg of (4/pi)^{it/2} Gamma((3/2+it)/2)
    def Z(t):
        s = mp.mpf('0.5') + 1j*t
        th = mp.im(mp.loggamma((s+1)/2)) + t/2*mp.log(4/mp.pi)
        return mp.re(mp.exp(1j*th)*mp.dirichlet(s,[0,1,0,-1]))
    zs=[]; t=mp.mpf('0.5'); h=mp.mpf('0.05'); prev=Z(t)
    while t<T:
        t2=t+h; cur=Z(t2)
        if prev*cur<0: zs.append(mp.findroot(Z,(t,t2),solver='anderson'))
        t,prev=t2,cur
    return zs
def vhat_zeros(path, T, sign_variant):
    d=json.load(open(path)); c=d['c']; q=d['q']
    mp.mp.dps=60
    v=[mp.mpf(x) for x in d['v']]; L=mp.log(c); a=L/2
    tn=[1]+[mp.sqrt(2)]*(len(v)-1)
    def F(z):
        s=sum(((-1)**n if sign_variant else 1)*v[n]*tn[n]/(z*z-(2*mp.pi*n/L)**2) for n in range(len(v)))
        return z*mp.sin(z*a)*s
    zs=[]; z=mp.mpf('0.3'); h=mp.mpf('0.02'); prev=F(z)
    while z<T:
        z2=z+h; cur=F(z2)
        if prev*cur<0:
            r=mp.findroot(F,(z,z2),solver='anderson')
            if min(abs(r-2*mp.pi*n/L) for n in range(len(v)))>1e-8: zs.append(r)
        z,prev=z2,cur
    mp.mp.dps=40
    return c,q,zs
if __name__=='__main__':
    Tmax=float(sys.argv[2]); path=sys.argv[1]
    Lz=chi4_zeros(Tmax)
    for variant in (0,):
        c,q,V=vhat_zeros(path,Tmax,variant)
        print(f'c={c} variant={variant} Tc=2πc/q={float(2*mp.pi*c/q):.2f}  #Lzeros={len(Lz)} #vhat zeros={len(V)}')
        for g in Lz:
            near=min(V,key=lambda x:abs(x-g)) if V else None
            print(f'  gamma={mp.nstr(g,12):>16}  nearest vhat={mp.nstr(near,12):>16}  |diff|={mp.nstr(abs(near-g),3)}')
