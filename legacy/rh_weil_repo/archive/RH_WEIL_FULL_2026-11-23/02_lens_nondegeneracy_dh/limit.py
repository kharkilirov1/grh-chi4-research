import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import json, glob, mpmath as mp
from meas import load
mp.mp.dps=30
def Xi(x):
    s=mp.mpf('0.5')+1j*x
    return mp.re(mp.power(4/mp.pi,(s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,[0,1,0,-1]))
X=mp.mpf(45)
nXi2=2*mp.quad(lambda x: Xi(x)**2,mp.linspace(0,X,10))   # |Xi|^2 decays ~e^{-pi x/2}, tail beyond 45 negligible
kappa=mp.sqrt(2*mp.pi/nXi2)
print('kappa0 = sqrt(2pi)/||Xi|| =',mp.nstr(kappa,10))
for c in [6,8,10,12,14,17,20,24,28,33,40,48]:
    ps=sorted(glob.glob(f'min_c{c}_N*.json'),key=lambda p:-int(p.split('_N')[1].split('.')[0]))
    if not ps: continue
    d,c,L,a,F,fa=load(ps[0])
    sgn=mp.sign(F(mp.mpf('0.01')))
    pts=mp.linspace(0,X,46)
    cross=2*mp.quad(lambda x: sgn*F(x)*kappa*Xi(x),pts)/(2*mp.pi)   # <v, kappa*Phi>
    dist2=2-2*cross     # ||v - kappa Phi||^2 with ||v||=||kappa Phi||=1
    print(f'c={c:2d}  <v,Phi/|Phi|>={mp.nstr(cross,10)}  ||v-Phi/|Phi|||={mp.nstr(mp.sqrt(max(dist2,0)),6)}',flush=True)
