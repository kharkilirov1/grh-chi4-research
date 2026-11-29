import mpmath as mp
import numpy as np
from check_qwen_prep import glmp, build_QA, get_wglob_coeffs

mp.mp.dps = 50
c = 14; N = 80
Q, A, C, L = build_QA(c, N, 50)
E, V = mp.eigsy(Q)
u0 = V[:, 0]
a = L / 2; T = mp.pi * c / 2

# 1. Check cumulative integral (1/pi) int_0^Xi sigma_exact(xi) |hat_u0(xi)|^2 dxi!
# IMPORTANT: Check sign of (-1)**n in hat_u0!
# In build_QA, phi_0 = 1/sqrt(L), phi_n = sqrt(2/L)*cos(n*w*y) on [0, L].
# Wait: u0(t) on [-a, a] has y = t + a in [0, L], so cos(n*w*(t+a)) = (-1)^n cos(n*w*t)!
# Let's verify Parseval norm (1/pi) int_0^inf |hat_u0(xi)|^2 dxi == 1.0 AND Q_u0 == E[0]!
u0_fl = [u0[n] for n in range(N + 1)]
def hat_u0_exact(xi):
    # u0(t) = sum (-1)^n c_n cos(n*pi*t/a) / sqrt(L) on [-a, a]
    # int_{-a}^a cos(n*pi*t/a) cos(xi*t) dt = (-1)^n * 2 * xi * sin(a*xi) / (xi^2 - (n*pi/a)^2)
    # Wait: (-1)^n * (-1)^n = +1!!
    # EARLIER in check_qwen_prep.py I put ((-1)**n) TWICE? Let's check!
    # Yes! In check_qwen_prep.py line 106 I had ((-1)**n) * val where val ALREADY had ((-1)**n)!
    # THAT shifted u0 back to y=0 instead of y=L/2! Good thing Qwen checked the integral!!
    if abs(xi) < 1e-12:
        return u0_fl[0] * mp.sqrt(L)
    s = mp.mpf(0); w0 = 2 * mp.pi / L
    for n in range(N + 1):
        cn = u0_fl[0] if n == 0 else mp.sqrt(2) * u0_fl[n]
        den = xi*xi - (n*w0)**2
        val = a if abs(den) < 1e-12 else 2 * xi * mp.sin(a * xi) / den  # (-1)^n cancels (-1)^n!
        s += cn * val
    return s / mp.sqrt(L)

pr_p = [3, 5, 7, 11, 13]
chi4 = lambda p: 1 if p % 4 == 1 else -1
def sigma_ex_mp(xi):
    arch = mp.re(mp.digamma(mp.mpf('0.75') + 0.5j * xi)) + mp.log(4 / mp.pi)
    psum = mp.fsum(mp.log(p) * ((1 - mp.mpf(1)/p) / abs(1 - chi4(p) * mp.power(p, -mp.mpf('0.5') - 1j*xi))**2 - 1) for p in pr_p)
    return arch - psum

print("=== SECTION 2: Cumulative integral (1/pi) int_0^Xi sigma_exact(xi) |hat_u0(xi)|^2 dxi ===", flush=True)
cum_norm = mp.mpf(0); cum_Q = mp.mpf(0)
for b_hi in [1.0, 2.0, 4.0, 6.02, 8.0, 12.0, 20.0, 44.0, 80.0]:
    b_lo = mp.mpf(0) if b_hi == 1.0 else prev_hi
    xs, xw = glmp(40, mp.mpf(b_lo), mp.mpf(b_hi))
    for x, w in zip(xs, xw):
        hu = hat_u0_exact(x)**2
        cum_norm += w * hu / mp.pi
        cum_Q += w * sigma_ex_mp(x) * hu / mp.pi
    prev_hi = b_hi
    print(f"  Xi={b_hi:5.2f}: cum_norm={float(cum_norm):.8f} | cum_Q={mp.nstr(cum_Q, 8)}", flush=True)

# 2. SECTION 4: Replace Xi(xi) in w_glob with truncated Euler product Xi_c(xi)!
print("\n=== SECTION 4: Test L-free Xi_c(xi) in w_glob at c=14 (N=80, dps=55) ===", flush=True)
def test_wglob_Xic(c_val, N_val, dps_val, NX, NU, mode='euler'):
    mp.mp.dps = dps_val
    Q_m, _, _, L_m = build_QA(c_val, N_val, dps_val)
    E_m, _ = mp.eigsy(Q_m)
    a_m = L_m / 2; T_m = mp.pi * c_val / 2
    tn = [mp.mpf(1)] + [mp.sqrt(2)] * N_val
    xs, xw = glmp(NX, mp.mpf(0), 2 * T_m)
    us, uw = glmp(NU, mp.mpf(0), a_m)

    # Primes 2 < p <= c_val
    isprime = [True] * (int(c_val) + 1); isprime[:2] = [False, False]
    ps = []
    for p in range(3, int(c_val) + 1):
        if isprime[p]:
            ps.append(p)
            for x in range(p * p, int(c_val) + 1, p): isprime[x] = False
    chi = lambda p: (1 if p % 4 == 1 else -1)

    def Xi_c(x):
        s = mp.mpf('0.5') + 1j * x
        E_prod = mp.mpc(1)
        for p in ps:
            E_prod /= (1 - chi(p) * mp.power(p, -s))
        return mp.re(mp.power(4 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * E_prod)

    def Xi_full(x):
        s = mp.mpf('0.5') + 1j * x
        return mp.re(mp.power(4 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * mp.dirichlet(s, [0, 1, 0, -1]))

    def psi(xi):
        return (xi/2)*mp.asin(xi/2) + mp.sqrt(1 - xi*xi/4) - 1

    alpha = mp.mpf('0.02'); beta = mp.mpf('0.7'); T23 = mp.power(T_m, mp.mpf(2)/3)
    fn_xi = Xi_c if mode == 'euler' else Xi_full
    F = []
    for x, w in zip(xs, xw):
        xi = x / T_m; s_sq = mp.sqrt(1 - xi*xi/4); z = (1 - xi*xi/4) * T23
        pref = mp.power((1 + s_sq)/2, -(a_m - mp.mpf('0.5')))
        bar = mp.power(z*z + beta*beta, -mp.mpf('0.125')) * mp.exp(-alpha / mp.power(z, mp.mpf('1.5')))
        F.append(w * fn_xi(x) * mp.exp(T_m * psi(xi)) * pref * bar)
    COSU = [[mp.cos(x * u) for x in xs] for u in us]
    wu = [mp.fsum(f * cs for f, cs in zip(F, row)) / mp.pi for row in COSU]
    cf = mp.matrix([2 * mp.fsum(uw[j] * wu[j] * tn[n] * ((-1)**n) * mp.cos(2*mp.pi*n*us[j]/L_m) / mp.sqrt(L_m) for j in range(NU)) for n in range(N_val+1)])
    nr = (cf.T * cf)[0]; e_val = (cf.T * Q_m * cf)[0] / nr
    print(f"  c={c_val} [{mode:5s}]: E={mp.nstr(e_val, 6)}, lam0={mp.nstr(E_m[0], 6)}, E/lam0={mp.nstr(e_val/E_m[0], 6)}, E/lam1={mp.nstr(e_val/E_m[1], 4)}", flush=True)

test_wglob_Xic(14, 80, 55, 140, 200, 'full')
test_wglob_Xic(14, 80, 55, 140, 200, 'euler')
test_wglob_Xic(28, 140, 65, 220, 300, 'euler')
