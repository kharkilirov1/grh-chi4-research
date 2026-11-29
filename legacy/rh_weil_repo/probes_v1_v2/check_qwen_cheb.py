import mpmath as mp
import numpy as np

def glmp(n, lo, hi):
    xs, ws = np.polynomial.legendre.leggauss(n)
    X, W = [], []
    for x0 in xs:
        x = mp.mpf(x0)
        for _ in range(4):
            p = mp.legendre(n, x)
            dp = n * (x * p - mp.legendre(n - 1, x)) / (x * x - 1)
            x -= p / dp
        p = mp.legendre(n, x)
        dp = n * (x * p - mp.legendre(n - 1, x)) / (x * x - 1)
        X.append((hi - lo) / 2 * x + (hi + lo) / 2)
        W.append((hi - lo) / 2 * 2 / ((1 - x * x) * dp * dp))
    return X, W

def build_M(c, N, dps):
    mp.mp.dps = dps
    q = 4; L = mp.log(c); w = 2 * mp.pi / L
    sig = mp.mpf('0.5'); alpha = (sig + 1) / 2
    chi = lambda n: (1 if n % 4 == 1 else -1 if n % 4 == 3 else 0)
    isprime = [True] * (int(c) + 1); isprime[:2] = [False, False]
    pr = []
    for p in range(2, int(c) + 1):
        if isprime[p]:
            for x in range(p * p, int(c) + 1, p): isprime[x] = False
            x = p; k = 1
            while x <= c:
                if chi(p): pr.append((mp.log(x), chi(p)**k * mp.log(p) / mp.power(x, sig)))
                x *= p; k += 1
    def tail(b):
        s1 = mp.mpc(0); s2 = mp.mpc(0); r = mp.exp(-2*L); scale = mp.exp(-2*alpha*L)
        for k in range(10000):
            d = 2*(alpha + k) - 1j*b; e = scale * r**k
            t1 = e/d; t2 = e*(L/d + 1/d**2); s1 += t1; s2 += t2
            if abs(t1) < mp.power(10, -dps-10): break
        return s1, s2
    t0 = mp.re(tail(0)[0]); const = mp.digamma(alpha) + mp.log(q/mp.pi) + 2*t0
    As, Ac, Acy, pS, pC, pY = [], [], [], [], [], []
    for n in range(N + 1):
        b = w*n; t1, t2 = tail(b); zz = alpha + 1j*b/2
        As.append(mp.im(mp.digamma(zz))/2 - mp.im(t1))
        Ac.append(-(mp.re(mp.digamma(zz)) - mp.digamma(alpha))/2 - (mp.re(t1) - t0))
        Acy.append(mp.re(mp.polygamma(1, zz))/4 - mp.re(t2))
        pS.append(sum(W*mp.sin(b*y) for y, W in pr))
        pC.append(sum(W*mp.cos(b*y) for y, W in pr))
        pY.append(sum(W*y*mp.cos(b*y) for y, W in pr))
    sg = lambda n: (n > 0) - (n < 0)
    def Q(n, m):
        if n == m:
            k = abs(n); return -2*Ac[k] + const + 2*Acy[k]/L - 2*pC[k] + 2*pY[k]/L
        return -(sg(m)*(As[abs(m)]+pS[abs(m)]) - sg(n)*(As[abs(n)]+pS[abs(n)]))/(mp.pi*(n-m))
    M = mp.matrix(N+1); M[0,0] = Q(0,0)
    for m in range(1, N+1): M[0,m] = M[m,0] = mp.sqrt(2)*Q(0,m)
    for n in range(1, N+1):
        for m in range(n, N+1): M[n,m] = M[m,n] = Q(n,m) + Q(n,-m)
    return M, L

print("=== TEST (b): Energy of pure arcsin ansatz v_c(t) = exp(-c*arcsin(e^{2|t|}/c)) ===", flush=True)
for c, N, dps, NU in [(14, 80, 50, 180), (28, 140, 65, 280)]:
    M, L_mp = build_M(c, N, dps)
    E, V = mp.eigsy(M)
    a = L_mp / 2
    us, uw = glmp(NU, mp.mpf(0), a)
    vals = [mp.exp(-c * mp.asin(mp.exp(2 * u) / c)) for u in us]
    tn = [mp.mpf(1)] + [mp.sqrt(2)] * N
    # Use (-1)**n matching engine_qs [0, L] centering (t=0 at y=L/2)
    cf = mp.matrix([
        2 * mp.fsum(uw[j] * vals[j] * tn[n] * ((-1)**n) * mp.cos(2 * mp.pi * n * us[j] / L_mp) / mp.sqrt(L_mp) for j in range(NU))
        for n in range(N + 1)
    ])
    nr = (cf.T * cf)[0]
    e_vc = (cf.T * M * cf)[0] / nr
    ov = abs((cf.T * V[:, 0])[0]) / mp.sqrt(nr)
    print(f"c={c:2d} N={N}: lam0={mp.nstr(E[0], 5)}, E(v_c)={mp.nstr(e_vc, 5)}, E/lam0={mp.nstr(e_vc/E[0], 6)}, E/lam1={mp.nstr(e_vc/E[1], 4)}, 1-|ov|^2={mp.nstr(1 - ov*ov, 4)}", flush=True)

print("\n=== TEST (a): Prefactor Psi_c(s) normalized at center u0(0) ===", flush=True)
s_grid = [0.005, 0.01, 0.02, 0.04, 0.08, 0.16, 0.32, 0.60, 1.00]
for c, N, dps in [(28, 160, 65), (42, 200, 85)]:
    M, L_mp = build_M(c, N, dps)
    E, V = mp.eigsy(M)
    a = L_mp / 2
    c_vec = [V[0, 0]] + [mp.sqrt(2) * V[n, 0] for n in range(1, N + 1)]
    u0_0 = sum(((-1)**n) * c_vec[n] for n in range(N + 1)) / mp.sqrt(L_mp)
    if u0_0 < 0:
        c_vec = [-x for x in c_vec]
        u0_0 = -u0_0
    # Psi_center(s) = (u0(a-s)/u0(0)) * exp(c * (arcsin(e^-2s) - arcsin(1/c)))
    # Notice: at s=a (t=0), Psi_center(a) = 1.0!
    print(f"--- c={c} N={N} ---", flush=True)
    for s_f in s_grid:
        s = mp.mpf(str(s_f))
        t = a - s
        u = sum(((-1)**n) * c_vec[n] * mp.cos(n * mp.pi * t / a) for n in range(N + 1)) / mp.sqrt(L_mp)
        psi = (u / u0_0) * mp.exp(c * (mp.asin(mp.exp(-2 * s)) - mp.asin(mp.mpf(1) / c)))
        print(f"  s={s_f:5.3f}: Psi_c(s) = {float(psi):.5f}", flush=True)
