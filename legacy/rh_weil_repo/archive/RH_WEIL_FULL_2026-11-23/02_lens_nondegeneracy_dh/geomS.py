import sys, mpmath as mp
mp.mp.dps=20
CH=[0,1,0,-1]
def arch(sig,x): return mp.log(4/mp.pi)+mp.re(mp.digamma((sig+1)/2+0.5j*x))
def S(sig,x):
    s=sig+1j*x
    return arch(sig,x)+2*mp.re(mp.dirichlet(s,CH,1)/mp.dirichlet(s,CH))
def B(sig):  # 2*sum_{n odd} Lambda(n) n^-sig  (trivial Euler-product bound for |2 Re L'/L|)
    return 2*(-mp.diff(mp.zeta,sig)/mp.zeta(sig)-mp.log(2)/(mp.power(2,sig)-1))
def Xcut(sig):  # smallest X with arch(sig,x)>=B(sig) for |x|>=X (arch increasing in |x|)
    b=B(sig)
    if arch(sig,0)>=b: return mp.mpf(0)
    return mp.findroot(lambda x: arch(sig,x)-b, mp.mpf(5)*mp.e**b)
for sig in [mp.mpf(x) for x in sys.argv[1:]]:
    b=B(sig); X=Xcut(sig)
    Xscan=min(X,mp.mpf(400))
    xs=[Xscan*k/4000 for k in range(4001)]
    vals=[S(sig,x) for x in xs]; i=min(range(len(vals)),key=lambda k: vals[k])
    print(f'sigma={mp.nstr(sig,4)}: B(sigma)={mp.nstr(b,5)}  arch(0)={mp.nstr(arch(sig,0),5)}  X(sigma)={mp.nstr(X,5)}  min S on [0,{mp.nstr(Xscan,4)}] = {mp.nstr(vals[i],6)} at x={mp.nstr(xs[i],5)}  S(0)={mp.nstr(vals[0],6)}',flush=True)
