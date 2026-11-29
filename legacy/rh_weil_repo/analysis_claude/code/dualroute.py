"""Dual route: operator values vs explicit-formula zero sums  Q(f) = 2 * sum_{gamma>0} |F(gamma)|^2  (GRH).
Uses chain_c{c}_N{Nm}.json (coefficients of J u0 and v0 in the orthonormal Legendre basis)."""
import sys, json
import mpmath as mp
mp.mp.dps = 45
c, Nm, zfile = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
D = json.load(open(f'chain_c{c}_N{Nm}.json'))
zeros = [mp.mpf(z) for z in json.load(open(zfile))]
a = mp.mpf(D['a'])
De = list(range(0, Nm, 2))


def FT_even(coef, gam):
    z = a * gam
    s = mp.mpf(0)
    for c_k, k in zip(coef, De):
        jk = mp.sqrt(mp.pi / (2 * z)) * mp.besselj(k + mp.mpf(0.5), z)
        s += c_k * mp.sqrt(2 * a * (2 * k + 1)) * (-1) ** (k // 2) * jk
    return s


g = [mp.mpf(x) for x in D['g']]
v0 = [mp.mpf(x) for x in D['v0']]
QeJu, mu, l0 = mp.mpf(D['QeJu']), mp.mpf(D['mu']), mp.mpf(D['l0'])
S0 = S2 = Sv = mp.mpf(0)
T = mp.pi * c / 2
print(f"c={c}: {len(zeros)} zeros up to {mp.nstr(zeros[-1],6)}; T_c={mp.nstr(T,5)}")
cum = []
for gam in zeros:
    G = FT_even(g, gam)
    V = FT_even(v0, gam)
    S0 += 2 * G ** 2
    S2 += 2 * gam ** 2 * G ** 2
    Sv += 2 * V ** 2
    cum.append((gam, S0, S2, Sv))
for frac in (0.5, 1, 1.5, 2, 3, 4, 5, 6, 7):
    lim = frac * T
    last = [r for r in cum if r[0] <= lim]
    if last:
        gam, s0, s2, sv = last[-1]
        print(f"  gamma<={mp.nstr(lim,5)} ({frac}T): sum|G|^2/QeJu={mp.nstr(s0/QeJu,6)}  sum g^2|G|^2/lam0o={mp.nstr(s2/mu,6)}  sum|V0|^2/lam0e={mp.nstr(sv/l0,6)}")
print(f"  Gamma_eff from zeros (partial) = {mp.nstr(mp.sqrt(S2/S0),7)}   from operator = {mp.nstr(mp.sqrt(mu/QeJu),7)}")
