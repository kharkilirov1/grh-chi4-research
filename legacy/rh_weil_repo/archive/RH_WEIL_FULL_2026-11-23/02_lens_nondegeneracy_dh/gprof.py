import sys, json, glob, mpmath as mp
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
mp.mp.dps=60
from profile import Phi, kappa
etas=[mp.mpf(x) for x in ('1','0.9','0.8','0.6','0.4','0.25','0.15','0.08')]
print('g(eta) = -log(v/(kappa*Phi))/T_c at depth s=-log(eta)/2 ;  Gaussian law predicts g=eta^2/8')
print('eta:   '+'  '.join(f'{float(e):>7.3f}' for e in etas))
print('eta^2/8'+'  '.join(f'{float(e*e/8):>7.4f}' for e in etas))
for c in map(int,sys.argv[1:]):
    p=sorted(glob.glob(f'min_c{c}_N*.json'),key=lambda p:-int(p.split('_N')[1].split('.')[0]))[0]
    d=json.load(open(p)); v=[mp.mpf(x) for x in d['v']]; N=len(v)-1
    L=mp.log(c); a=L/2; tn=[1]+[mp.sqrt(2)]*N; nv=mp.sqrt(sum(x*x for x in v))
    f=lambda t: sum(v[n]*tn[n]*(-1)**n*mp.cos(2*mp.pi*n*t/L) for n in range(N+1))/mp.sqrt(L)/nv
    s0=mp.sign(f(0)); T=mp.pi*c/2
    gs=[-mp.log(s0*f(a+mp.log(e)/2)/(kappa*Phi(a+mp.log(e)/2)))/T for e in etas]
    print(f'c={c:2d}  '+'  '.join(f'{float(g):>7.4f}' for g in gs))
