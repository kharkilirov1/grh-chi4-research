"""Virial (Pohozaev) identity for eigenfunctions f of Q_a:
   I_arch := (1/2pi) int r Phi_inf'(r) |F(r)|^2 dr  =  2 sum_{n<c} c_n log n * g_f'(log n)  + B,
   Phi_inf(r) = log(4/pi) + Re psi(3/4 + i r/2),  g_f(l) = int f(y) f(y-l) dy,  c_n = Lambda(n)chi(n)/sqrt(n),
   B = boundary term (continuum: O(A^2) ~ lambda*T; Galerkin: O(f(a)^2 log N)).
Consequence:  mass of F above R  <=  (|PV| + |B|) / m(R),  m(R) = min_{r>=R} r Phi_inf'(r)."""
import sys, json
import mpmath as mp
from flint import arb, ctx
import weil_chi4 as W
mp.mp.dps = 40; ctx.prec = 160
def a2m(x):
    m, e = x.mid().man_exp(); return mp.mpf((int(m), int(e)))
c, Nm = int(sys.argv[1]), int(sys.argv[2])
D = json.load(open(f'chain_c{c}_N{Nm}.json')); a = mp.mpf(D['a']); T = mp.pi * c / 2
De = list(range(0, Nm, 2)); Do = list(range(1, Nm + 1, 2))
n = 360
nodes = [arb.legendre_p_root(n, k, weight=True) for k in range(n)]
X = [a * a2m(x) for x, w in nodes]; Wt = [a * a2m(w) for x, w in nodes]
def mk(coef, degs):
    cs = [(mp.mpf(ck) * mp.sqrt((2 * k + 1) / (2 * a)), k) for ck, k in zip(coef, degs)]
    f = lambda y: mp.fsum(ck * mp.legendre(k, y / a) for ck, k in cs)
    df = lambda y: mp.fsum(ck * mp.diff(lambda t: mp.legendre(k, t), y / a) / a for ck, k in cs)
    return f, df
GQ = [(a2m(x), a2m(w)) for x, w in [arb.legendre_p_root(140, k, weight=True) for k in range(140)]]
dPhi = lambda r: -mp.im(mp.psi(1, mp.mpf(3) / 4 + 1j * r / 2)) / 2
m = lambda R: R * dPhi(R)
for name, coef, degs, trig in (('v0 (even ground)', D['v0'], De, mp.cos), ('u0 (odd ground)', D['u'], Do[:len(D['u'])], mp.sin)):
    f, df = mk(coef, degs)
    fx = [f(x) for x in X]
    FT = lambda r: mp.fsum(w * v * trig(r * x) for w, v, x in zip(Wt, fx, X))
    nrm = mp.fsum(w * v * v for w, v in zip(Wt, fx))
    dr = mp.mpf(1) / 20
    R = [dr * (i + mp.mpf(1) / 2) for i in range(int(3 * T / dr))]
    F2 = [FT(r) ** 2 for r in R]
    Iarch = mp.fsum(r * dPhi(r) * x for r, x in zip(R, F2)) * dr / mp.pi / nrm   # (1/2pi) int_R = (1/pi) int_0^inf
    def gp(l):  # g'(l) = -int_{l-a}^{a} f(y) f'(y-l) dy - f(l-a) f(-a)
        lo, hi = l - a, a
        s = mp.fsum(w * f((hi + lo) / 2 + (hi - lo) / 2 * x) * df((hi + lo) / 2 + (hi - lo) / 2 * x - l) * (hi - lo) / 2
                    for x, w in GQ)
        return -s - f(l - a) * f(-a)
    PV = 0; terms = []
    for nn, p in W.prime_powers_upto(c):
        t = 2 * mp.log(p) * W.chi4(nn) / mp.sqrt(nn) * mp.log(nn) * gp(mp.log(nn)) / nrm
        PV += t; terms.append((nn, t))
    print(f"c={c} {name}: I_arch={mp.nstr(Iarch,8)}  2*sum c_n log n g'(log n)={mp.nstr(PV,8)}  I_arch-PV={mp.nstr(Iarch-PV,3)}  (f(a)^2={mp.nstr(f(a)**2,3)})")
    print("     prime echo terms:", "  ".join(f"n={nn}:{mp.nstr(t,3)}" for nn, t in terms))
    mass = lambda Rc: mp.fsum(x for r, x in zip(R, F2) if r > Rc) * dr / mp.pi / nrm
    for Rc in (1, 2, 3):
        print(f"     R={Rc}: m(R)={mp.nstr(m(Rc),4)}  virial bound mass(>R) <= |PV|/m(R) = {mp.nstr(abs(PV)/m(Rc),4)}   actual mass(>R)={mp.nstr(mass(Rc),4)}")
