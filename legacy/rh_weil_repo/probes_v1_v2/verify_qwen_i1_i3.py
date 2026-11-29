"""Test Qwen's inequalities (I1), (I2), (I3) at c = 14, 28 (and check N-stability of v0(a)/v1(a))."""
import mpmath as mp, time
from math import isqrt

def chi4(n): return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

def build_Qe_Qo_fast(c_val, N, dps=65):
    mp.mp.dps = dps
    c = mp.mpf(c_val)
    L = mp.log(c); a = L / 2; two_a = L
    primes = [p for p in range(3, int(c_val) + 1) if all(p % d for d in range(2, isqrt(p) + 1))]
    pp = []
    for p in primes:
        lp = mp.log(p); pk, m = p, 1
        while pk <= c_val:
            pp.append((pk, lp * m, lp * (chi4(p) ** m) / mp.sqrt(pk)))
            pk *= p; m += 1
    alphas = [mp.mpf(2 * j) + mp.mpf('1.5') for j in range(45)]
    c_pows = [c ** (-al) for al in alphas]
    log4pi = mp.log(4 / mp.pi)
    S = [mp.mpf(0)] * (N + 1); D = [mp.mpf(0)] * (N + 1)
    tail_0 = sum(cp / (al * al) for cp, al in zip(c_pows, alphas))
    D[0] = log4pi + mp.psi(0, mp.mpf('0.75')) + mp.psi(1, mp.mpf('0.75')) / (4 * a) - tail_0 / a - sum(2 * wk * (1 - yk / two_a) for _, yk, wk in pp)
    for m in range(1, N + 1):
        wm = m * mp.pi / a; wm2 = wm * wm; z = mp.mpf('0.75') + 1j * wm / 2
        p0, p1 = mp.psi(0, z), mp.psi(1, z)
        S[m] = mp.im(p0) / 2 - sum(cp * wm / (al * al + wm2) for cp, al in zip(c_pows, alphas)) + sum(wk * mp.sin(wm * yk) for _, yk, wk in pp)
        D[m] = log4pi + mp.re(p0) + mp.re(p1) / (4 * a) - sum(cp * (al * al - wm2) / ((al * al + wm2) ** 2) for cp, al in zip(c_pows, alphas)) / a - sum(2 * wk * (1 - yk / two_a) * mp.cos(wm * yk) for _, yk, wk in pp)

    sqrt2 = mp.sqrt(2)
    Qe = mp.matrix(N + 1, N + 1); Qo = mp.matrix(N, N)
    Qe[0, 0] = D[0]
    for n in range(1, N + 1):
        Qo[n - 1, n - 1] = D[n] - S[n] / (mp.pi * n)
        Qe[n, n] = D[n] + S[n] / (mp.pi * n)
        sn = -1 if (n & 1) else 1
        Qe[0, n] = Qe[n, 0] = -sn * sqrt2 * S[n] / (mp.pi * n)
        for m in range(n + 1, N + 1):
            s = -1 if ((n - m) & 1) else 1
            den = mp.pi * (n * n - m * m)
            Qo[n - 1, m - 1] = Qo[m - 1, n - 1] = -2 * s * (n * S[m] - m * S[n]) / den
            Qe[n, m] = Qe[m, n] = -2 * s * (m * S[m] - n * S[n]) / den
    return Qe, Qo, L

for c_val, N, dps in [(14, 90, 55), (28, 140, 65)]:
    t0 = time.time()
    Qe, Qo, L = build_Qe_Qo_fast(c_val, N, dps)
    Ee, Ve = mp.eigsy(Qe)
    Eo = mp.eigsy(Qo, eigvals_only=True)
    sqrt2 = mp.sqrt(2)
    # Note: in Argon's closed-form basis, e_k(a) = sqrt(2/L) * (+1) (since (-1)^k is absorbed into e_k!)
    # Let's check R_n = V[0, n] * v_n(a) where v_n(a) = (V[0, n] + sqrt2 * sum_{k>=1} V[k, n]) / sqrt(L):
    R = []
    va = []
    for n in range(N + 1):
        vna = (Ve[0, n] + sqrt2 * mp.fsum(((-1)**k) * Ve[k, n] for k in range(1, N + 1))) / mp.sqrt(L)
        va.append(vna)
        R.append(Ve[0, n] * vna)
    neg_R = sum(1 for r in R if r <= 0)
    term1 = R[1] / (Ee[1] - Eo[0])
    tail_sum = mp.fsum(abs(R[n]) / (Ee[n] - Eo[0]) for n in range(2, N + 1))
    theta = tail_sum / term1
    I2 = Ve[0, 0] / Ve[0, 1]
    T_c = mp.pi * c_val / 2
    I3_over_Tc2 = (va[0] / va[1]) * (Ee[1] / Ee[0]) / (T_c ** 2)
    gap_over_Tc2 = ((Eo[0] - Ee[0]) / Ee[0]) / (T_c ** 2)
    print(f"c={c_val} (N={N}, {time.time()-t0:.1f}s): neg_R={neg_R}/{N+1} | theta={mp.nstr(theta, 4)} | I2={mp.nstr(I2, 5)} | I3/Tc^2={mp.nstr(I3_over_Tc2, 5)} | gap/Tc^2={mp.nstr(gap_over_Tc2, 5)}", flush=True)
