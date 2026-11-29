import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import json, glob, mpmath as mp
from meas import load, Z
mp.mp.dps=30
def Xi(x):
    s=mp.mpf('0.5')+1j*x
    return mp.re(mp.power(4/mp.pi,(s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,[0,1,0,-1]))
kappa=mp.mpf('1.225792005')
# <x^2> under Xi^2
num=2*mp.quad(lambda x: x*x*Xi(x)**2,mp.linspace(0,45,10)); den=2*mp.quad(lambda x: Xi(x)**2,mp.linspace(0,45,10))
print('<x^2>_Xi =',mp.nstr(num/den,8))
xs=[mp.mpf(x) for x in ('0.5','2','4','8','11.5','14.5','17.3','20','22.4','24.5')]
for c in [14,20,28,33,40,48]:
    p=sorted(glob.glob(f'min_c{c}_N*.json'),key=lambda p:-int(p.split('_N')[1].split('.')[0]))[0]
    d,c,L,a,F,fa=load(p); s=mp.sign(F(mp.mpf('0.5')))
    ys=[c*mp.log(s*F(x)/(kappa*Xi(x))) for x in xs]
    # least squares y = beta x^2 - alpha
    n=len(xs); X2=[x*x for x in xs]; mx=sum(X2)/n; my=sum(ys)/n
    beta=sum((u-mx)*(y-my) for u,y in zip(X2,ys))/sum((u-mx)**2 for u in X2); alpha=beta*mx-my
    res=max(abs(y-(beta*u-alpha)) for u,y in zip(X2,ys))
    print(f'c={c}: beta={mp.nstr(beta,5)} alpha={mp.nstr(alpha,5)} maxres={mp.nstr(res,3)}  c*log(R/kappa) at x:', ' '.join(mp.nstr(y,4) for y in ys),flush=True)
