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

def build_QA(c, N, dps):
    mp.mp.dps = dps
    q = 4; L = mp.log(c); w = 2 * mp.pi / L
    sig = mp.mpf('0.5'); alpha = (sig + 1) / 2
    chi = lambda n: (1 if n % 4 == 1 else -1 if n % 4 == 3 else 0)
    isprime = [True] * (int(c) + 1); isprime[:2] = [False, False]
    pr = []; theta_gt2 = mp.mpf(0)
    for p in range(2, int(c) + 1):
        if isprime[p]:
            for x in range(p * p, int(c) + 1, p): isprime[x] = False
            if p > 2: theta_gt2 += mp.log(p)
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
    def Q_el(n, m, with_p=True):
        if n == m:
            k = abs(n); val = -2*Ac[k] + const + 2*Acy[k]/L
            if with_p: val += -2*pC[k] + 2*pY[k]/L
            return val
        pm = pS[abs(m)] if with_p else 0; pn = pS[abs(n)] if with_p else 0
        return -(sg(m)*(As[abs(m)]+pm) - sg(n)*(As[abs(n)]+pn))/(mp.pi*(n-m))
    Q = mp.matrix(N+1); A = mp.matrix(N+1)
    Q[0,0] = Q_el(0,0,True); A[0,0] = Q_el(0,0,False) + theta_gt2
    for m in range(1, N+1):
        Q[0,m] = Q[m,0] = mp.sqrt(2)*Q_el(0,m,True)
        A[0,m] = A[m,0] = mp.sqrt(2)*Q_el(0,m,False)
    for n in range(1, N+1):
        for m in range(n, N+1):
            Q[n,m] = Q[m,n] = Q_el(n,m,True) + Q_el(n,-m,True)
            A[n,m] = A[m,n] = Q_el(n,m,False) + Q_el(n,-m,False) + (theta_gt2 if n==m else 0)
    C = A - Q  # C^* C = sum_{p<=c} (log p) P_a K_p P_a
    return Q, A, C, L

def get_wglob_coeffs(c, N, dps, NX, NU):
    mp.mp.dps = dps
    L = mp.log(c); a = L / 2; T = mp.pi * c / 2
    tn = [mp.mpf(1)] + [mp.sqrt(2)] * N
    xs, xw = glmp(NX, mp.mpf(0), 2 * T)
    us, uw = glmp(NU, mp.mpf(0), a)
    def Xi(x):
        s = mp.mpf('0.5') + 1j * x
        return mp.re(mp.power(4/mp.pi, (s+1)/2) * mp.gamma((s+1)/2) * mp.dirichlet(s, [0,1,0,-1]))
    def psi(xi):
        return (xi/2)*mp.asin(xi/2) + mp.sqrt(1 - xi*xi/4) - 1
    alpha = mp.mpf('0.02'); beta = mp.mpf('0.7'); T23 = mp.power(T, mp.mpf(2)/3)
    F = []
    w_vals = []
    for x, w in zip(xs, xw):
        xi = x / T; s = mp.sqrt(1 - xi*xi/4); z = (1 - xi*xi/4) * T23
        pref = mp.power((1 + s)/2, -(a - mp.mpf('0.5')))
        bar = mp.power(z*z + beta*beta, -mp.mpf('0.125')) * mp.exp(-alpha / mp.power(z, mp.mpf('1.5')))
        val = Xi(x) * mp.exp(T * psi(xi)) * pref * bar
        F.append(w * val)
        w_vals.append(val)
    # Full L^2(R) norm of F^{-1}[w_glob]: (1/(2*pi)) int_{-2T}^{2T} |w_glob(x)|^2 dx = (1/pi) int_0^{2T} |w_glob(x)|^2 dx
    norm_R_sq = mp.fsum(w * (val * val) for w, val in zip(xw, w_vals)) / mp.pi
    COSU = [[mp.cos(x * u) for x in xs] for u in us]
    wu = [mp.fsum(f * cs for f, cs in zip(F, row)) / mp.pi for row in COSU]
    cf = mp.matrix([2 * mp.fsum(uw[j] * wu[j] * tn[n] * ((-1)**n) * mp.cos(2*mp.pi*n*us[j]/L) / mp.sqrt(L) for j in range(NU)) for n in range(N+1)])
    norm_a_sq = (cf.T * cf)[0]
    return cf, norm_a_sq, norm_R_sq

# Test (b) and (c) at c=14 (N=80, dps=55)
print("=== TESTS (b) and (c) at c=14, N=80, dps=55 ===", flush=True)
Q, A, C, L = build_QA(14, 80, 55)
E, V = mp.eigsy(Q)
u0 = V[:, 0]
cf, na_sq, nr_sq = get_wglob_coeffs(14, 80, 55, 140, 200)
cf_unit = cf / mp.sqrt(na_sq)

A_u0 = (u0.T * A * u0)[0]; C_u0 = (u0.T * C * u0)[0]; Q_u0 = (u0.T * Q * u0)[0]
A_v0 = (cf_unit.T * A * cf_unit)[0]; C_v0 = (cf_unit.T * C * cf_unit)[0]; Q_v0 = (cf_unit.T * Q * cf_unit)[0]
tail_leak = (nr_sq - na_sq) / nr_sq

print(f"u0_even: A = {mp.nstr(A_u0, 42)}")
print(f"         C = {mp.nstr(C_u0, 42)}")
print(f"         Q = {mp.nstr(Q_u0, 12)}")
print(f"v0(V1) : A = {mp.nstr(A_v0, 42)}")
print(f"         C = {mp.nstr(C_v0, 42)}")
print(f"         Q = {mp.nstr(Q_v0, 12)}")
print(f"Test (c) tail leak int_|t|>a |F^-1 w_glob|^2 / int_R = {mp.nstr(tail_leak, 8)} vs lam0 = {mp.nstr(E[0], 8)} (ratio = {float(tail_leak/E[0]):.4f})", flush=True)

# Test (a): frequency-resolved energy density at c=14
print("\n=== TEST (a): Frequency energy density sigma_exact(xi) * |hat_u(xi)|^2 at c=14 ===", flush=True)
mp.mp.dps = 30
a = L / 2; T = mp.pi * 14 / 2
pr_p = [3, 5, 7, 11, 13]
chi4 = lambda p: 1 if p % 4 == 1 else -1
# Compute hat_u0(xi) and hat_vc(xi) for vc = exp(-14*arcsin(e^{2|t|}/14))
us, uw = glmp(160, mp.mpf(0), a)
vc_vals = [mp.exp(-14 * mp.asin(mp.exp(2 * u) / 14)) for u in us]
vc_norm = mp.sqrt(2 * mp.fsum(uw[j] * vc_vals[j]**2 for j in range(160)))
vc_vals = [x / vc_norm for x in vc_vals]
tn = [mp.mpf(1)] + [mp.sqrt(2)] * 80
u0_fl = [u0[n] for n in range(81)]

def hat_u0(xi):
    if abs(xi) < 1e-12: return float(u0_fl[0] * mp.sqrt(L))
    s = mp.mpf(0); w0 = 2 * mp.pi / L
    for n in range(81):
        cn = u0_fl[0] if n == 0 else mp.sqrt(2) * u0_fl[n]
        den = xi*xi - (n*w0)**2
        val = a if abs(den) < 1e-12 else ((-1)**n) * 2 * xi * mp.sin(a * xi) / den
        # Note (-1)**n in engine_qs means center is y=L/2 -> multiply by (-1)**n:
        s += ((-1)**n) * cn * val
    return float(s / mp.sqrt(L))

def hat_vc(xi):
    return float(2 * mp.fsum(uw[j] * vc_vals[j] * mp.cos(xi * us[j]) for j in range(160)))

def sigma_ex(xi):
    arch = float(mp.re(mp.digamma(mp.mpf('0.75') + 0.5j * xi)) + mp.log(4 / mp.pi))
    psum = 0.0
    for p in pr_p:
        kp = (1 - 1.0/p) / abs(1 - chi4(p) * (p**(-0.5 - 1j*xi)))**2
        psum += math.log(p) * (kp - 1.0)
    return arch - psum

import math
print(f"  {'xi':>6} | {'sigma(xi)':>10} | {'|hat_u0|^2':>11} | {'sig*|u0|^2':>11} | {'|hat_vc|^2':>11} | {'sig*|vc|^2':>11}", flush=True)
for xi in [0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 6.02, 8.0, 10.24, 15.0, 22.0, 30.0, 44.0]:
    sig = sigma_ex(xi)
    h0 = hat_u0(xi)**2; hc = hat_vc(xi)**2
    print(f"  {xi:6.2f} | {sig:10.4f} | {h0:11.3e} | {sig*h0:11.3e} | {hc:11.3e} | {sig*hc:11.3e}", flush=True)
