import json, sys
import mpmath as mp
mp.mp.dps = 50
c, Nm = int(sys.argv[1]), int(sys.argv[2])
D = json.load(open(f'chain_c{c}_N{Nm}.json')); a = mp.mpf(D['a'])
v0 = [mp.mpf(x) for x in D['v0']]; De = list(range(0, Nm, 2))
def val(coef, x):
    return mp.fsum(ck * mp.sqrt((2*k+1)/(2*a)) * mp.legendre(k, x/a) for ck, k in zip(coef, De))
print(f"c={c} Nm={Nm}: profile test v0(a-d)*sqrt(log(1/d)) (flat => (log 1/d)^(-1/2) boundary law); grid ~ a*pi^2/(2N^2)={mp.nstr(a*mp.pi**2/(2*Nm**2),2)}")
for e in [1, 1.5, 2, 2.5, 3, 3.5, 4]:
    d = mp.mpf(10)**(-e)
    v = val(v0, a - d)
    print(f"  d=1e-{e}: v0={mp.nstr(v,6)}  v0*sqrt(log(1/d))={mp.nstr(v*mp.sqrt(mp.log(1/d)),6)}   v0*log(1/d)={mp.nstr(v*mp.log(1/d),6)}")
print('  v0(a) =', mp.nstr(val(v0, a), 6))
