import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import glob, mpmath as mp
from meas import load
mp.mp.dps=40
def Xi(x):
    s=mp.mpf('0.5')+1j*x
    return mp.re(mp.power(4/mp.pi,(s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,[0,1,0,-1]))
kappa=mp.mpf('1.22579200467')
xis=[0.25,0.5,0.75,1.0,1.25,1.5,2.0]
print('phi(xi) = 8T*log(h/kappa)/x^2 at x = xi*T (median over a window avoiding zeros); Gaussian law: phi=1')
for c in [20,28,40,48]:
    p=sorted(glob.glob(f'min_c{c}_N*.json'),key=lambda p:-int(p.split('_N')[1].split('.')[0]))[0]
    d,c,L,a,F,fa=load(p); T=mp.pi*c/2; s=mp.sign(F(mp.mpf('0.5')))
    row=[]
    for xi in xis:
        x0=xi*T; vals=[]
        for k in range(-6,7):
            x=x0+mp.mpf(k)/4
            X=Xi(x)
            if abs(X)<1e-3*max(abs(Xi(x0-1)),abs(Xi(x0+1)),abs(X)): continue
            r=s*F(x)/X
            if r>0: vals.append(8*T*mp.log(r/kappa)/x**2)
        vals.sort(); row.append(vals[len(vals)//2] if vals else mp.nan)
    print(f'c={c:2d} T={mp.nstr(T,4):>6} b_N/T={mp.nstr(2*mp.pi*d["N"]/L/T,3)}  ',' '.join(f'{float(r):7.3f}' for r in row),flush=True)
