import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import json, mpmath as mp
from meas import load
mp.mp.dps=30
q=3
def Xi(x):
    s=mp.mpf('0.5')+1j*x
    return mp.re(mp.power(q/mp.pi,(s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,[0,1,-1]))
den=2*mp.quad(lambda x: Xi(x)**2,mp.linspace(0,45,10)); num=2*mp.quad(lambda x: x*x*Xi(x)**2,mp.linspace(0,45,10))
kappa=mp.sqrt(2*mp.pi/den); m2=num/den
print('q=3 kappa=',mp.nstr(kappa,8),' <x^2>=',mp.nstr(m2,6))
for p in ['q3min_c20_N86.json','q3min_c33_N147.json']:
    d,c,L,a,F,fa=load(p); s=mp.sign(F(mp.mpf('0.5')))
    for x in [mp.mpf(t) for t in ('0.5','2','4','8','14.5','20')]:
        y=c*mp.log(s*F(x)/(kappa*Xi(x)))
        print(f'  c={c} x={mp.nstr(x,3)}  c*log(R/kappa)={mp.nstr(y,5)}   pred 1/(4pi):{mp.nstr((x*x-m2)/(4*mp.pi),5)}  pred 1/(3pi):{mp.nstr((x*x-m2)/(3*mp.pi),5)}')
