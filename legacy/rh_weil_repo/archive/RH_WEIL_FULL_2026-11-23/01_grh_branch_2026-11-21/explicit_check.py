# Independent check: explicit formula  Q(v) = sum_rho |vhat(gamma)|^2  (all low zeros on the line)
import json, sys, mpmath as mp
mp.mp.dps = 30
def Zfun(t):
    s = mp.mpf('0.5') + 1j*t
    th = mp.im(mp.loggamma((s+1)/2)) + t/2*mp.log(4/mp.pi)
    return mp.re(mp.exp(1j*th)*mp.dirichlet(s,[0,1,0,-1]))
def zeros(T, h=mp.mpf('0.08')):
    zs=[]; t=mp.mpf('0.5'); prev=Zfun(t)
    while t<T:
        t2=t+h; cur=Zfun(t2)
        if prev*cur<0: zs.append(mp.findroot(Zfun,(t,t2),solver='anderson'))
        t,prev=t2,cur
    return zs
def Nsmooth(T,q=4):  # Riemann-von Mangoldt for odd primitive chi: (T/2pi)log(qT/2pi e) + 1/8-ish
    return T/(2*mp.pi)*mp.log(q*T/(2*mp.pi*mp.e))
T=mp.mpf(sys.argv[1]); files=sys.argv[2:]
Z=zeros(T); print('zeros found up to',T,':',len(Z),' smooth N(T)~',mp.nstr(Nsmooth(T),6))
json.dump([str(z) for z in Z],open(f'chi4_zeros_T{int(T)}.json','w'))
for path in files:
    d=json.load(open(path)); c=d['c']; mp.mp.dps=40
    v=[mp.mpf(x) for x in d['v']]; L=mp.log(c); a=L/2; tn=[mp.mpf(1)]+[mp.sqrt(2)]*(len(v)-1)
    nv=mp.sqrt(sum(x*x for x in v))
    fhat=lambda z: 2*z*mp.sin(z*a)/mp.sqrt(L)*sum(v[n]*tn[n]/(z*z-(2*mp.pi*n/L)**2) for n in range(len(v)))/nv
    fa=sum(v[n]*tn[n] for n in range(len(v)))/mp.sqrt(L)/nv   # f(+-a)
    S=2*sum(abs(fhat(g))**2 for g in Z)
    tail=(2*fa**2/mp.pi)*(mp.log(4*T/(2*mp.pi))+1)/T
    eps=mp.mpf(d['eps'])
    print(f'c={c} |v|={mp.nstr(nv,6)} f(a)={mp.nstr(fa,4)}  sum_zeros<T={mp.nstr(S,8)}  tail~{mp.nstr(tail,3)}  total={mp.nstr(S+tail,8)}  lambda0(eps)={mp.nstr(eps,8)}  ratio={mp.nstr((S+tail)/eps,6)}')
    # per-zero values at the first few zeros, and derivative
    for g in Z[:6]:
        der=mp.diff(fhat,g)
        print(f'    gamma={mp.nstr(g,8)}  |vhat(gamma)|={mp.nstr(abs(fhat(g)),3)}  |vhat\'|={mp.nstr(abs(der),4)}  sqrt(l0)={mp.nstr(mp.sqrt(eps),3)}')
    mp.mp.dps=30
