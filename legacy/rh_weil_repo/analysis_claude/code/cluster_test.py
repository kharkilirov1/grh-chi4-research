"""Sensitivity of windowed-interpolation constants to a near-coincident pair of nodes (fake zero at gamma_j+eta)."""
import json, mpmath as mp
mp.mp.dps = 40
c = 28; a = mp.log(c) / 2; T = mp.pi * c / 2; p = 2
Z0 = [mp.mpf(z) for z in json.load(open('zeros_chi4_320.json'))]
def F(p, z):
    if z == 0: return mp.sqrt(mp.pi) * mp.gamma(p + 1) / mp.gamma(p + mp.mpf(3) / 2)
    z = abs(z); return mp.sqrt(mp.pi) * mp.gamma(p + 1) * (2 / z) ** (p + mp.mpf(1) / 2) * mp.besselj(p + mp.mpf(1) / 2, z)
K = lambda g, h: a / 2 * (F(p, a * (g - h)) - F(p, a * (g + h)))
def consts(Z, Y0, Y1):
    L = [g for g in Z if g <= Y0]; Bf = [g for g in Z if Y0 < g <= Y1]; Hh = [g for g in Z if g > Y1]
    B = mp.matrix([[K(gi, gj) for gj in L] for gi in L]); Bi = B ** -1
    Cm = mp.matrix([[a / 2 * (F(2 * p, a * (gi - gj)) - F(2 * p, a * (gi + gj))) for gj in L] for gi in L])
    on = lambda rows: mp.sqrt(max(mp.eigsy((mp.matrix([[K(g, gj) for gj in L] for g in rows]) * Bi).T * (mp.matrix([[K(g, gj) for gj in L] for g in rows]) * Bi))[0]))
    return on(Bf), on(Hh), mp.sqrt(max(mp.eigsy(Bi.T * Cm * Bi)[0]))
Y0, Y1 = 0.625 * T, 0.875 * T
L = [g for g in Z0 if g <= Y0]
print(f"c={c} p={p} low = zeros <= {mp.nstr(Y0,4)} ({len(L)}), buffer to {mp.nstr(Y1,4)}; pi/a={mp.nstr(mp.pi/a,4)}")
t, e, M = consts(Z0, Y0, Y1); print(f"  no fake zero:                tau={mp.nstr(t,4)} eps={mp.nstr(e,4)} M={mp.nstr(M,4)}")
for where, j in (('deep (2nd low zero)', 1), ('at band edge (last low zero)', len(L) - 1)):
    for eta in (0.3, 0.1, 0.03, 0.01):
        Z = sorted(Z0 + [L[j] + (eta if where.startswith('deep') else -eta)])
        t, e, M = consts(Z, Y0, Y1)
        print(f"  {where:28s} eta={eta:<5} (a*eta={mp.nstr(a*eta,2)}): tau={mp.nstr(t,4):>9} eps={mp.nstr(e,4):>10} M={mp.nstr(M,4)}")
