"""Exact windowed kernels: phi=(1-x^2/a^2)^p,  int_{-a}^a phi cos(w x) dx = a*F_p(a w),
F_p(z) = sqrt(pi) Gamma(p+1) (2/z)^(p+1/2) J_{p+1/2}(z).  Odd problem: sin-sin kernels."""
import sys, json
import mpmath as mp
mp.mp.dps = 40
c = int(sys.argv[1]); a = mp.log(c) / 2; T = mp.pi * c / 2
Z = [mp.mpf(z) for z in json.load(open('zeros_chi4_320.json'))]
def F(p, z):
    if z == 0:
        return mp.sqrt(mp.pi) * mp.gamma(p + 1) / mp.gamma(p + mp.mpf(3) / 2)
    z = abs(z)
    return mp.sqrt(mp.pi) * mp.gamma(p + 1) * (2 / z) ** (p + mp.mpf(1) / 2) * mp.besselj(p + mp.mpf(1) / 2, z)
Kss = lambda p, g, h: a / 2 * (F(p, a * (g - h)) - F(p, a * (g + h)))
def run(p, th0, th1):
    Y0, Y1 = th0 * T, th1 * T
    L = [g for g in Z if g <= Y0]; Bf = [g for g in Z if Y0 < g <= Y1]; Hh = [g for g in Z if g > Y1]
    B = mp.matrix([[Kss(p, gi, gj) for gj in L] for gi in L]); Bi = B ** -1
    Cm = mp.matrix([[Kss(2 * p, gi, gj) for gj in L] for gi in L])
    def opn(rows):
        Mx = mp.matrix([[Kss(p, g, gj) for gj in L] for g in rows]) * Bi
        return mp.sqrt(max(mp.eigsy(Mx.T * Mx)[0]))
    M = mp.sqrt(max(mp.eigsy(Bi.T * Cm * Bi)[0]))
    return len(L), len(Bf), opn(Bf), opn(Hh), M
print(f"c={c}  T_c={mp.nstr(T,5)}  (eps: zeros up to 320)")
for th0, th1 in ((0.5, 1.0), (0.5, 1.5), (1.0, 1.5)):
    for p in (0, 1, 2, 3, 4, 6):
        nl, nb, tau, eps, M = run(p, th0, th1)
        print(f"  Y0={th0}T Y1={th1}T p={p}: #low={nl} #buf={nb} tau={mp.nstr(tau,4):>8} eps={mp.nstr(eps,4):>10} M={mp.nstr(M,4):>7}  need tau,eps << gamma1/Y0={mp.nstr(Z[0]/(th0*T),3)}", flush=True)
