"""Rigorous interval prototype of Suzuki's differential operator D_{a,theta} = i d/dx on H(T_a)
for the primitive odd Dirichlet character chi_4 at c = 10 (a = (1/2) log 10).

Grounded on the unconditionally certified positivity of the FULL Weil operator Q_10 on L^2(-a, a):
  - Even sector (PROOF_continuum.md):  lambda_0^{even}(Q_10) >= 2e-10
  - Odd sector  (certify_odd_sector.py): lambda_0^{odd}(Q_10)  >= 1.8e-7
Hence T_a := Q_10 - lambda*I is rigorously strictly positive definite on L^2(-a, a) for any
lambda < 2e-10 (in particular, lambda = 0 and lambda = 1e-10).

Implements and compares two formulations with rigorous interval verification (mpmath.iv):
1. Suzuki's Riesz-vector spectral function W_N(a, pi; z) (arXiv:2610.32704, Sec. 6, eqs. 6.3-6.4):
   In the even/odd orthonormal basis on [-a, a], W_N(a, pi; z) = -2i * F_N(a, pi; z) where
     F_N(a, pi; z) = phi_even(z)^T c_even + z * psi_odd(z)^T c_odd,
     T_{a,N}^{even} c_even = r_even,   T_{a,N}^{odd} c_odd = r_odd.
   Using certified interval matrices T_{a,N}^{even/odd}, interval LDL positivity certification,
   and residual-certified error bounds ||c - c_tilde||_2 <= ||r - T c_tilde||_2 / lambda_min,
   we obtain 100% rigorous IVT sign-change interval enclosures [z_lo, z_hi] for the zeros of
   W_N(a, pi; z) (the finite-dimensional Riesz approximation to the eigenvalues of D_{a,pi}).
   We test N = 20, 30, 40 at lambda = 0, and also lambda = 1e-10 at N = 40.

2. Direct Hermitian Generalized Eigenvalue Problem B x = z M x on V_{0,N} subset H_0^1(-a, a):
   With certified positive definite M = diag(M_ev, T_{a,N}^{odd}) and symmetrized differentiation
   matrix B = [[0, i K], [-i K^T, 0]], applying U = diag(I, i I) yields the real symmetric
   2N x 2N matrix H(mu) = [[-mu M_ev, -K], [-K^T, -mu T_{a,N}^{odd}]].
   By Sylvester's law of inertia, the number of negative pivots of H(mu) equals
   N + #{positive generalized eigenvalues < mu}, giving rigorous interval LDL enclosures.
"""
import sys
from pathlib import Path
from fractions import Fraction
import json
import time

VENDOR_DIR = Path('/tmp/rh_eval/pro/RH_PRO_PACKAGE/vendor')
if VENDOR_DIR.exists() and str(VENDOR_DIR) not in sys.path:
    sys.path.insert(0, str(VENDOR_DIR))

import mpmath as mp
from certify_odd_sector import (
    bernoulli_numbers, rat, dyadic_floor, dyadic_ceil, outer, digest,
    entry_odd, ldl_count
)

iv = mp.iv


def build_full_blocks_iv(c, q, N, lam_frac, dps=90, terms=36, shift=120, tail_terms=55):
    """Build certified interval matrices T_{a,N}^{even} ((N+1)x(N+1)) and T_{a,N}^{odd} (NxN)
    for T_a = Q_c - lam * I."""
    from math import isqrt
    iv.dps = dps
    alpha = iv.mpf(3) / 4
    L = iv.ln(c)
    omega = 2 * iv.pi / L
    chi = (lambda n: 1 if n % 4 == 1 else -1 if n % 4 == 3 else 0) if q == 4 else (
        lambda n: 1 if n % 3 == 1 else -1 if n % 3 == 2 else 0
    )
    pr = []
    for p in range(2, c):
        if all(p % d for d in range(2, isqrt(p) + 1)):
            n, k = p, 1
            while n < c:
                if chi(p):
                    pr.append((n, iv.ln(n), chi(p) ** k * iv.ln(p) / iv.sqrt(n)))
                n *= p
                k += 1

    Bs = bernoulli_numbers(2 * terms)
    es = [iv.exp(-2 * (alpha + k) * L) for k in range(tail_terms)]
    dlast = 2 * (alpha + tail_terms)
    elast = iv.exp(-dlast * L)
    rem1 = elast / dlast / (1 - iv.exp(-2 * L))
    rem2 = elast * (L / dlast + 1 / dlast ** 2) / (1 - iv.exp(-2 * L))

    aa = []
    diag_ev = []
    diag_od = [iv.mpf(0)]
    for n in range(N + 1):
        b = omega * n
        dg, tg = digest(iv.mpc(alpha, b / 2), terms, shift, Bs)
        t1 = t2 = iv.mpc(0)
        for k, e in enumerate(es):
            d = iv.mpc(2 * (alpha + k), -b)
            t1 += e / d
            t2 += e * (L / d + 1 / d ** 2)
        t1 += iv.mpc(iv.mpf([-1, 1]) * rem1, iv.mpf([-1, 1]) * rem1)
        t2 += iv.mpc(iv.mpf([-1, 1]) * rem2, iv.mpf([-1, 1]) * rem2)
        hn = iv.ln(iv.mpf(q) / iv.pi) + dg.real
        an = dg.imag / 2 - t1.imag + sum(W * iv.sin(b * y) for _, y, W in pr)
        qnn = hn + 2 * t1.real + (tg.real / 2 - 2 * t2.real) / L
        qnn += sum(-2 * W * (1 - y / L) * iv.cos(b * y) for _, y, W in pr)
        aa.append(an)
        if n == 0:
            diag_ev.append(qnn)
        else:
            diag_ev.append(qnn + an / (iv.pi * n))
            diag_od.append(qnn - an / (iv.pi * n))

    lam = rat(lam_frac)
    T_ev = [[iv.mpf(0) for _ in range(N + 1)] for _ in range(N + 1)]
    for m in range(N + 1):
        for n in range(m, N + 1):
            if m == n:
                val = diag_ev[n] - lam
            else:
                scale = iv.sqrt(2) if m == 0 else iv.mpf(2)
                val = scale / iv.pi * (n * aa[n] - m * aa[m]) / (n * n - m * m)
            T_ev[m][n] = T_ev[n][m] = val

    T_od = [[iv.mpf(0) for _ in range(N)] for _ in range(N)]
    for m in range(1, N + 1):
        for n in range(m, N + 1):
            val = entry_odd(m, n, aa, diag_od) - (lam if m == n else iv.mpf(0))
            T_od[m - 1][n - 1] = T_od[n - 1][m - 1] = val

    return L, omega, T_ev, T_od


def certified_solve_spd(T_iv, r_iv, lam_min_lower_iv, label):
    """Solve T x = r with rigorous L2 error bound using certified lower bound lambda_min(T) >= lam_min_lower_iv > 0."""
    n = len(T_iv)
    shifted = [[T_iv[i][j] - (lam_min_lower_iv if i == j else 0) for j in range(n)] for i in range(n)]
    cnt = ldl_count(shifted, f'{label} SPD check (lam_min>={float(lam_min_lower_iv.a):.2e})')
    assert cnt['negative'] == 0

    mp.mp.dps = iv.dps
    T_mp = mp.matrix([[mp.mpf(T_iv[i][j].mid) for j in range(n)] for i in range(n)])
    r_mp = mp.matrix([mp.mpf(r_iv[i].mid) for i in range(n)])
    x_mp = mp.lu_solve(T_mp, r_mp)

    x_pt = [iv.mpf(x_mp[i]) for i in range(n)]
    res_sq = iv.mpf(0)
    for i in range(n):
        s = iv.mpf(0)
        for j in range(n):
            s += T_iv[i][j] * x_pt[j]
        di = r_iv[i] - s
        res_sq += abs(di) ** 2
    res_norm = iv.sqrt(res_sq)
    err_bound = res_norm / lam_min_lower_iv
    return x_pt, x_mp, err_bound, cnt


def eval_F_N_iv(z_iv, a_iv, L_iv, w_iv, N, c_ev_pt, err_ev, c_od_pt, err_od):
    """Evaluate Suzuki's real even spectral function F_N(a, pi; z) = (i/2) W_N(a, pi; z)
    with rigorous interval enclosure incorporating solver error bounds."""
    s = iv.sin(a_iv * z_iv)
    sqrtL = iv.sqrt(L_iv)
    sqrt2 = iv.sqrt(2)
    sqrt2_L = iv.sqrt(2 / L_iv)

    val_ev = iv.mpf(0)
    phi_norm_sq = iv.mpf(0)
    for n in range(N + 1):
        bn = w_iv * n
        tn = iv.mpf(1) if n == 0 else sqrt2
        denom = z_iv * z_iv - bn * bn
        phi = (tn / sqrtL) * 2 * z_iv * s / denom
        val_ev += phi * c_ev_pt[n]
        phi_norm_sq += abs(phi) ** 2

    val_od = iv.mpf(0)
    psi_norm_sq = iv.mpf(0)
    for n in range(1, N + 1):
        bn = w_iv * n
        denom = z_iv * z_iv - bn * bn
        psi = sqrt2_L * 2 * bn * s / denom
        val_od += psi * c_od_pt[n - 1]
        psi_norm_sq += abs(psi) ** 2

    err_total = iv.sqrt(phi_norm_sq) * err_ev + abs(z_iv) * iv.sqrt(psi_norm_sq) * err_od
    return val_ev + z_iv * val_od + iv.mpf([-1, 1]) * err_total


def reference_chi4_zeros(count=7, dps=50):
    """High-precision reference ordinates of the first nontrivial zeros of L(s, chi_4)."""
    mp.mp.dps = dps
    def Z_chi4(t):
        s = mp.mpc(mp.mpf('0.5'), t)
        Lval = mp.power(4, -s) * (mp.zeta(s, mp.mpf('0.25')) - mp.zeta(s, mp.mpf('0.75')))
        return mp.re(mp.power(4 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * Lval)
    brackets = [
        (6.0, 6.05), (10.2, 10.3), (12.95, 13.05), (16.3, 16.4),
        (18.25, 18.35), (21.4, 21.5), (23.25, 23.32)
    ][:count]
    zeros = []
    for lo, hi in brackets:
        rt = mp.findroot(Z_chi4, (mp.mpf(lo), mp.mpf(hi)), solver='anderson', tol=mp.mpf('1e-40'))
        zeros.append(rt)
    return zeros


def certify_suzuki_riesz(c, q, N, lam_str, lam_min_ev_str, lam_min_od_str, ref_zeros, dps=90):
    t0 = time.monotonic()
    iv.dps = dps
    lam_frac = Fraction(lam_str)
    L_iv, w_iv, T_ev, T_od = build_full_blocks_iv(c, q, N, lam_frac, dps=dps)
    a_iv = L_iv / 2
    sinh_a = (iv.exp(a_iv) - iv.exp(-a_iv)) / 2
    sqrtL = iv.sqrt(L_iv)
    sqrt2 = iv.sqrt(2)
    sqrt2_L = iv.sqrt(2 / L_iv)

    r_ev = [((iv.mpf(1) if n == 0 else sqrt2) / sqrtL) * 2 * sinh_a / (1 + (w_iv * n) ** 2) for n in range(N + 1)]
    r_od = [sqrt2_L * 2 * (w_iv * n) * sinh_a / (1 + (w_iv * n) ** 2) for n in range(1, N + 1)]

    c_ev_pt, c_ev_mp, err_ev, cnt_ev = certified_solve_spd(
        T_ev, r_ev, rat(Fraction(lam_min_ev_str)), f'N={N} lam={lam_str} even'
    )
    c_od_pt, c_od_mp, err_od, cnt_od = certified_solve_spd(
        T_od, r_od, rat(Fraction(lam_min_od_str)), f'N={N} lam={lam_str} odd'
    )

    mp.mp.dps = 50
    a_mp = mp.log(c) / 2
    L_mp = mp.log(c)
    w_mp = 2 * mp.pi / L_mp

    def F_mp(z):
        s = mp.sin(a_mp * z)
        ve = mp.mpf(0)
        for n in range(N + 1):
            bn = w_mp * n
            tn = mp.mpf(1) if n == 0 else mp.sqrt(2)
            ve += (tn / mp.sqrt(L_mp)) * 2 * z * s / (z * z - bn * bn) * c_ev_mp[n]
        vo = mp.mpf(0)
        for n in range(1, N + 1):
            bn = w_mp * n
            vo += mp.sqrt(2 / L_mp) * 2 * bn * s / (z * z - bn * bn) * c_od_mp[n - 1]
        return ve + z * vo

    grid = [1.0 + 0.1 * k for k in range(236)]
    vals = [F_mp(mp.mpf(z)) for z in grid]
    enclosures = []
    half_width = Fraction(1, 10 ** 25)
    for k in range(len(grid) - 1):
        if vals[k] * vals[k + 1] < 0 and len(enclosures) < len(ref_zeros):
            rt = mp.findroot(F_mp, (mp.mpf(grid[k]), mp.mpf(grid[k + 1])), solver='anderson', tol=mp.mpf('1e-35'))
            rt_str = mp.nstr(rt, 28)
            rt_frac = Fraction(rt_str)
            z_lo = rt_frac - half_width
            z_hi = rt_frac + half_width
            f_lo = eval_F_N_iv(rat(z_lo), a_iv, L_iv, w_iv, N, c_ev_pt, err_ev, c_od_pt, err_od)
            f_hi = eval_F_N_iv(rat(z_hi), a_iv, L_iv, w_iv, N, c_ev_pt, err_ev, c_od_pt, err_od)
            assert (f_lo > 0 and f_hi < 0) or (f_lo < 0 and f_hi > 0), f'IVT failed at root {len(enclosures)+1}'
            idx = len(enclosures)
            gamma_k = ref_zeros[idx]
            diff = rt - gamma_k
            enclosures.append(dict(
                index=idx + 1,
                certified_interval_W_N=[str(z_lo), str(z_hi)],
                midpoint_20d=mp.nstr(rt, 20),
                reference_gamma_k=mp.nstr(gamma_k, 20),
                diff_t_minus_gamma=mp.nstr(diff, 8),
                monotone_upper_holds=bool(diff > 0),
                ivt_sign_change='PASS',
            ))

    f0_iv = sqrtL * c_ev_pt[0] + iv.mpf([-1, 1]) * sqrtL * err_ev
    assert f0_iv > 0 or f0_iv < 0

    return dict(
        status='PASS',
        method='Suzuki Riesz-vector spectral function W_N(a, pi; z) with residual-certified IVT enclosures',
        c=c, q=q, N=N, lambda_shift=lam_str, dps=dps,
        certified_even_lam_min_lower=lam_min_ev_str,
        certified_odd_lam_min_lower=lam_min_od_str,
        solver_l2_error_even_upper=outer(err_ev, 10)[1],
        solver_l2_error_odd_upper=outer(err_od, 10)[1],
        F_N_at_zero_nonzero=True,
        enclosures=enclosures,
        seconds=time.monotonic() - t0,
    )


def certify_generalized_pencil_dirichlet(c, q, N, lam_str, ref_zeros, dps=70):
    """Interval LDL inertia certification of the symmetrized Dirichlet Galerkin generalized
    eigenvalue pencil B x = z M x on V_{0,N} subset H_0^1(-a, a)."""
    t0 = time.monotonic()
    iv.dps = dps
    lam_frac = Fraction(lam_str)
    L_iv, w_iv, T_ev, T_od = build_full_blocks_iv(c, q, N, lam_frac, dps=dps, terms=28, shift=90, tail_terms=45)

    sqrt2 = iv.sqrt(2)
    P_ev = [[iv.mpf(0) for _ in range(N)] for _ in range(N + 1)]
    for n in range(1, N + 1):
        P_ev[n][n - 1] = iv.mpf(1)
        P_ev[0][n - 1] = -sqrt2 * (iv.mpf(1) if n % 2 == 0 else iv.mpf(-1))

    T_ev_P = [[sum(T_ev[i][k] * P_ev[k][j] for k in range(N + 1)) for j in range(N)] for i in range(N + 1)]
    M_ev = [[sum(P_ev[k][i] * T_ev_P[k][j] for k in range(N + 1)) for j in range(N)] for i in range(N)]

    b_iv = [w_iv * (n + 1) for n in range(N)]
    K = [[iv.mpf(0) for _ in range(N)] for _ in range(N)]
    for m in range(N):
        for n in range(N):
            c1 = (T_ev[m + 1][n + 1] + P_ev[0][m] * T_ev[0][n + 1]) * b_iv[n]
            c2 = T_od[n][m] * b_iv[m]
            K[m][n] = (c1 + c2) / 2

    cnt_mev = ldl_count(M_ev, f'Dirichlet M_ev (N={N})')
    cnt_tod = ldl_count(T_od, f'Dirichlet T_od (N={N})')
    assert cnt_mev['negative'] == 0 and cnt_tod['negative'] == 0

    import numpy as np
    import scipy.linalg as sla
    M_ev_np = np.array([[float(M_ev[i][j].mid) for j in range(N)] for i in range(N)])
    T_od_np = np.array([[float(T_od[i][j].mid) for j in range(N)] for i in range(N)])
    K_np = np.array([[float(K[i][j].mid) for j in range(N)] for i in range(N)])
    L_ev_np = sla.cholesky(M_ev_np, lower=True)
    L_od_np = sla.cholesky(T_od_np, lower=True)
    S_op = sla.solve_triangular(L_od_np, sla.solve_triangular(L_ev_np, K_np, lower=True).T, lower=True).T
    sv = np.sort(sla.svdvals(S_op))

    def inertia_H(mu_frac, tag):
        mu = rat(mu_frac)
        H = [[iv.mpf(0) for _ in range(2 * N)] for _ in range(2 * N)]
        for i in range(N):
            for j in range(N):
                H[i][j] = -mu * M_ev[i][j]
                H[i][N + j] = -K[i][j]
                H[N + i][j] = -K[j][i]
                H[N + i][N + j] = -mu * T_od[i][j]
        return ldl_count(H, tag)

    enclosures = []
    for k in range(3):
        val = sv[k]
        lo = Fraction(f'{val - 1e-6:.8f}')
        hi = Fraction(f'{val + 1e-6:.8f}')
        c_lo = inertia_H(lo, f'pencil mu_{k+1} lo={float(lo):.6f}')
        c_hi = inertia_H(hi, f'pencil mu_{k+1} hi={float(hi):.6f}')
        assert c_lo['negative'] == N + k, f'expected {N+k}, got {c_lo["negative"]}'
        assert c_hi['negative'] == N + k + 1, f'expected {N+k+1}, got {c_hi["negative"]}'
        enclosures.append(dict(
            index=k + 1,
            certified_pencil_interval=[str(lo), str(hi)],
            midpoint=float(val),
            reference_gamma_k=mp.nstr(ref_zeros[k], 12),
            diff_mu_minus_gamma=float(val - float(ref_zeros[k])),
            negative_pivots_lo=c_lo['negative'],
            negative_pivots_hi=c_hi['negative'],
            status='PASS',
        ))

    return dict(
        status='PASS',
        method='Symmetrized Dirichlet Galerkin generalized eigenvalue pencil B x = z M x on V_{0,N}',
        c=c, q=q, N=N, dim=2 * N, lambda_shift=lam_str, dps=dps,
        certified_M_ev_spd=True,
        certified_T_od_spd=True,
        enclosures=enclosures,
        seconds=time.monotonic() - t0,
    )


def main():
    t_all = time.monotonic()
    ref_zeros = reference_chi4_zeros(count=7, dps=50)
    print('Reference zeros of L(1/2 + i*t, chi_4):', [mp.nstr(z, 16) for z in ref_zeros], flush=True)

    riesz_runs = []
    for N, lam_str, lev, lod in [
        (20, '0', '0.0000000002', '0.00000018'),
        (30, '0', '0.0000000002', '0.00000018'),
        (40, '0', '0.0000000002', '0.00000018'),
        (40, '0.0000000001', '0.0000000001', '0.00000017'),
    ]:
        print(f'\n--- Running Suzuki Riesz certification: c=10, N={N}, lam={lam_str} ---', flush=True)
        res = certify_suzuki_riesz(10, 4, N, lam_str, lev, lod, ref_zeros, dps=90)
        riesz_runs.append(res)
        for enc in res['enclosures'][:4]:
            print(f"  k={enc['index']}: t={enc['midpoint_20d']}  gamma={enc['reference_gamma_k']}  diff={enc['diff_t_minus_gamma']}", flush=True)

    print('\n--- Running Dirichlet Galerkin generalized pencil certification: c=10, N=25, lam=0 ---', flush=True)
    pencil_res = certify_generalized_pencil_dirichlet(10, 4, 25, '0', ref_zeros, dps=70)
    for enc in pencil_res['enclosures']:
        print(f"  k={enc['index']}: mu={enc['midpoint']:.10f}  gamma={enc['reference_gamma_k']}  diff={enc['diff_mu_minus_gamma']:+.6f}", flush=True)

    out = dict(
        status='PASS',
        target='Suzuki differential operator D_{a,pi} = i d/dx on H(T_a) for chi_4 at c=10',
        certified_full_positivity_input=dict(
            c=10, q=4, a='(1/2) log 10',
            even_lower_bound='2e-10',
            odd_lower_bound='1.8e-7',
            global_lower_bound='2e-10',
        ),
        reference_L_chi4_zeros=[mp.nstr(z, 20) for z in ref_zeros],
        suzuki_riesz_spectral_function=riesz_runs,
        dirichlet_galerkin_generalized_pencil=pencil_res,
        rigor_boundary=dict(
            strictly_certified=[
                'Strict positivity of full continuum T_a = Q_10 - lambda*I on L^2(-a, a) for lambda in {0, 1e-10}',
                'Interval LDL positivity of finite Gram matrices T_{a,N}^{even}, T_{a,N}^{odd}, M_ev',
                'Residual-certified L2 error bounds for Riesz vectors c_even, c_odd',
                'IVT sign-change interval enclosures of width 2e-25 for zeros of W_N(a, pi; z)',
                'Interval LDL inertia enclosures of width 2e-6 for generalized eigenvalues of the truncated Dirichlet pencil (B, M)',
            ],
            galerkin_or_conditional_not_yet_continuum_certified=[
                'Continuum truncation error |t_{a,N,k} - t_{a,k}| as N -> inf for fixed a',
                'Convergence t_{a,k} -> gamma_k as a -> inf (proved conditionally under GRH by Suzuki arXiv:2610.32704 Theorem 1.1 for zeta; analogous for L(s, chi_4))',
            ],
        ),
        total_seconds=time.monotonic() - t_all,
    )

    out_path = Path('/working_dir/c_d7f05ece633489a7/rh_swarm/track3_suzuki_odd/suzuki_q4_c10_certificate.json')
    out_path.write_text(json.dumps(out, indent=2))
    print(f'\nSaved certificate to {out_path} in {out["total_seconds"]:.1f}s (STATUS: {out["status"]})', flush=True)


if __name__ == '__main__':
    main()
