"""Fast check of I3a(N), I3b(N), and U1 (sqrt(2a)<e0, v_n>) at c=28, N=120..240."""
import mpmath as mp, time
from math import isqrt

def chi4(n): return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

mp.mp.dps = 65
c = mp.mpf(28)
L = mp.log(c); a = L / 2; two_a = L
primes = [p for p in range(3, 29) if all(p % d for d in range(2, isqrt(p) + 1))]
pp = []
for p in primes:
    lp = mp.log(p); pk, m = p, 1
    while pk <= 28:
        pp.append((pk, lp * m, lp * (chi4(p) ** m) / mp.sqrt(pk)))
        pk *= p; m += 1

N_max = 240
alphas = [mp.mpf(2 * j) + mp.mpf('1.5') for j in range(45)]
c_pows = [c ** (-al) for al in alphas]
log4pi = mp.log(4 / mp.pi)
S = [mp.mpf(0)] * (N_max + 1); D = [mp.mpf(0)] * (N_max + 1)
tail_0 = sum(cp / (al * al) for cp, al in zip(c_pows, alphas))
D[0] = log4pi + mp.psi(0, mp.mpf('0.75')) + mp.psi(1, mp.mpf('0.75')) / (4 * a) - tail_0 / a - sum(2 * wk * (1 - yk / two_a) for _, yk, wk in pp)
for m in range(1, N_max + 1):
    wm = m * mp.pi / a; wm2 = wm * wm; z = mp.mpf('0.75') + 1j * wm / 2
    p0, p1 = mp.psi(0, z), mp.psi(1, z)
    S[m] = mp.im(p0) / 2 - sum(cp * wm / (al * al + wm2) for cp, al in zip(c_pows, alphas)) + sum(wk * mp.sin(wm * yk) for _, yk, wk in pp)
    D[m] = log4pi + mp.re(p0) + mp.re(p1) / (4 * a) - sum(cp * (al * al - wm2) / ((al * al + wm2) ** 2) for cp, al in zip(c_pows, alphas)) / a - sum(2 * wk * (1 - yk / two_a) * mp.cos(wm * yk) for _, yk, wk in pp)

sqrt2 = mp.sqrt(2)
T_c = mp.pi * c / 2

for N in [120, 160, 200, 240]:
    t0 = time.time()
    ne = N + 1
    # Use unshifted convention (no (-1)^n) so v_n(a) = (v[0] + sqrt2 * sum v[k]) / sqrt(L)
    # Note: in closed form, (-1)^(n-m) was from y in [0, 2a]; removing (-1)^n puts t in [-a, a]:
    # Qe_unshifted[0, n] = -sqrt2 * S[n] / (pi * n), Qe_unshifted[n, m] = -2 * (m*S[m] - n*S[n]) / (pi*(n^2-m^2))
    Qe = mp.matrix(ne, ne)
    Qe[0, 0] = D[0]
    for n in range(1, ne):
        Qe[n, n] = D[n] + S[n] / (mp.pi * n)
        Qe[0, n] = Qe[n, 0] = -sqrt2 * S[n] / (mp.pi * n)
        for m in range(n + 1, ne):
            Qe[n, m] = Qe[m, n] = -2 * (m * S[m] - n * S[n]) / (mp.pi * (n * n - m * m))

    Qe_rev = mp.matrix(ne, ne)
    for i in range(ne):
        for j in range(ne): Qe_rev[i, j] = Qe[ne - 1 - i, ne - 1 - j]
    Lc = mp.cholesky(Qe_rev)
    def solve_rev(b):
        y = [mp.mpf(0)] * ne
        for i in range(ne): y[i] = (b[i] - sum(Lc[i, j] * y[j] for j in range(i))) / Lc[i, i]
        x = [mp.mpf(0)] * ne
        for i in range(ne - 1, -1, -1): x[i] = (y[i] - sum(Lc[j, i] * x[j] for j in range(i + 1, ne))) / Lc[i, i]
        return x

    v0_r = [mp.mpf(1) / (ne - i) for i in range(ne)]
    for _ in range(8):
        w = solve_rev(v0_r); nm = mp.sqrt(sum(z * z for z in w))
        v0_r = [z / nm for z in w]
    v0 = [v0_r[ne - 1 - i] for i in range(ne)]
    lam0 = sum(v0[i] * sum(Qe[i, j] * v0[j] for j in range(ne)) for i in range(ne))

    v1_r = [mp.mpf((-1)**i) / (ne - i) for i in range(ne)]
    for _ in range(12):
        dot = sum(v1_r[i] * v0_r[i] for i in range(ne))
        v1_r = [v1_r[i] - dot * v0_r[i] for i in range(ne)]
        w = solve_rev(v1_r)
        dot = sum(w[i] * v0_r[i] for i in range(ne))
        w = [w[i] - dot * v0_r[i] for i in range(ne)]
        nm = mp.sqrt(sum(z * z for z in w))
        v1_r = [z / nm for z in w]
    v1 = [v1_r[ne - 1 - i] for i in range(ne)]
    lam1 = sum(v1[i] * sum(Qe[i, j] * v1[j] for j in range(ne)) for i in range(ne))

    v0a = abs(v0[0] + sqrt2 * sum(((-1)**k) * v0[k] for k in range(1, ne))) / mp.sqrt(L)
    v1a = abs(v1[0] + sqrt2 * sum(((-1)**k) * v1[k] for k in range(1, ne))) / mp.sqrt(L)
    i3a = (v1a / v0a) / (T_c ** 2)
    i3b = (lam1 / lam0) / ((v1a / v0a) ** 2)
    u1_0 = mp.sqrt(L) * abs(v0[0])
    u1_1 = mp.sqrt(L) * abs(v1[0])
    print(f"c=28, N={N:3d} ({time.time()-t0:.1f}s): v0(a)={mp.nstr(v0a,4)}, v1(a)={mp.nstr(v1a,4)} | I3a={mp.nstr(i3a,5)} | I3b={mp.nstr(i3b,5)} | sqrt(2a)<e0,v0>={mp.nstr(u1_0,4)}, <e0,v1>={mp.nstr(u1_1,4)}", flush=True)
