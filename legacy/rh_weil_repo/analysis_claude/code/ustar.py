"""Near-line sensitivity: replacing two merged on-line zeros at t by t±iu shifts Q(v0) by ≈ -4u²|V0'(t)|² (even sector).
u*_trial(t) = sqrt(lam0)/(2|V0'(t)|): any pair with u > u* at height t breaks positivity at this c (to first order)."""
import sys, json, mpmath as mp
mp.mp.dps = 60
c, Nm = int(sys.argv[1]), int(sys.argv[2])
D = json.load(open(f'chain_c{c}_N{Nm}.json')); a = mp.mpf(D['a'])
zeros = [mp.mpf(z) for z in json.load(open('zeros_chi4_320.json'))]
v0 = [mp.mpf(x) for x in D['v0']]; l0 = mp.mpf(D['l0']); De = list(range(0, Nm, 2))
def V(g):
    z = a*g
    return mp.fsum(ck*mp.sqrt(2*a*(2*k+1))*(-1)**(k//2)*mp.sqrt(mp.pi/(2*z))*mp.besselj(k+mp.mpf(0.5), z) for ck, k in zip(v0, De))
T = mp.pi*c/2
print(f"c={c} lam0={mp.nstr(l0,4)} sqrt(lam0)={mp.nstr(mp.sqrt(l0),3)} T_c={mp.nstr(T,4)}")
rows = []
for g in zeros:
    if g > 3.2*T: break
    d = mp.diff(V, g); rows.append((g/T, mp.sqrt(l0)/(2*abs(d)), abs(V(g))**2*4/l0))
for lo, hi in ((0,0.5),(0.5,1),(1,1.5),(1.5,2),(2,2.5),(2.5,3.2)):
    b = [r for r in rows if lo <= r[0] < hi]
    if b:
        print(f"  t/T_c in [{lo},{hi}): {len(b):3d} zeros, u* min={mp.nstr(min(r[1] for r in b),3)}  max={mp.nstr(max(r[1] for r in b),3)}")
