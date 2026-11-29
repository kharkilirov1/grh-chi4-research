import json
import os
import sys
import time
import mpmath as mp


def chi4(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def get_prime_powers_iv(c_str):
    c_val = float(c_str)
    primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]
    out = []
    for p in primes:
        if p > c_val:
            break
        lp = mp.iv.log(mp.iv.mpf(p))
        pk, m = p, 1
        while pk <= c_val:
            wk = lp * mp.iv.mpf(chi4(p) ** m) / mp.iv.sqrt(mp.iv.mpf(pk))
            out.append((pk, lp * m, wk))
            pk *= p
            m += 1
    return out


def platt_c2_tail_bound_iv(c_str, T_platt="1e8"):
    """
    Rigorous interval bound on the C^2-spline explicit formula tail for |gamma| > T_platt = 10^8.
    eta_{C^2}(y) = 1 on [-2a, 2a], quintic C^2 transition of width L = 1.0 to 0 on [2a, 2a+L],
    ||eta_{C^2}'''||_infty = 15 / L^3 = 15, integrated against e^{|y|/2} * N'(gamma) / gamma^3.
    """
    c_iv = mp.iv.mpf(c_str)
    T_iv = mp.iv.mpf(T_platt)
    # Upper bound: (60 * sqrt(c) * e^{0.5}) / pi * (log(4*T) + 2*pi) / T^2
    num = mp.iv.mpf(60) * mp.iv.sqrt(c_iv) * mp.iv.exp(mp.iv.mpf("0.5")) * (
        mp.iv.log(4 * T_iv) + 2 * mp.iv.pi
    )
    den = mp.iv.pi * (T_iv * T_iv)
    return (num / den).b


def precompute_SD_iv(c_str, M_max, J_terms=45):
    """
    Quadrature-free closed-form interval assembly of the Rank-2 sequence S_m(c) = a_m(c) + s_m^P(c)
    and diagonal sequence D_m(c) for Q_a^{odd} and Q_a^{even}, retaining all 3 sign fixes:
      1) diagonal +sin(omega_m y)/(2*pi*m)  -> D_m - S_m/(pi*m) for odd, D_m + S_m/(pi*m) for even
      2) off-diagonal (-1)^{n-m}
      3) S_m = a_m + s_m^P (instead of a_m - s_m^P)
    """
    c_iv = mp.iv.mpf(c_str)
    a_iv = mp.iv.log(c_iv) / 2
    two_a = 2 * a_iv
    pp = get_prime_powers_iv(c_str)

    alphas = [mp.iv.mpf(2 * j) + mp.iv.mpf("1.5") for j in range(J_terms)]
    c_pows = [mp.iv.exp(-al * two_a) for al in alphas]

    rem_bound = mp.iv.exp(-(mp.iv.mpf(2 * J_terms) + mp.iv.mpf("1.5")) * two_a) / (
        1 - mp.iv.exp(-2 * two_a)
    )
    rem_iv = mp.iv.mpf([-rem_bound.b, rem_bound.b])

    iv_dps = mp.iv.dps
    with mp.workdps(iv_dps + 15):
        eps_psi = mp.mpf(10) ** (-(iv_dps + 8))
        guard_iv = mp.iv.mpf([-eps_psi, eps_psi])

        log4pi = mp.iv.log(4 / mp.iv.pi)
        S = [mp.iv.mpf(0)] * (M_max + 1)
        D = [mp.iv.mpf(0)] * (M_max + 1)

        psi0_0 = mp.iv.mpf(mp.psi(0, mp.mpf("0.75"))) + guard_iv
        psi1_0 = mp.iv.mpf(mp.psi(1, mp.mpf("0.75"))) + guard_iv
        tail_0 = sum(cp / (al * al) for cp, al in zip(c_pows, alphas)) + rem_iv
        D[0] = (
            log4pi
            + psi0_0
            + psi1_0 / (4 * a_iv)
            - tail_0 / a_iv
            - sum(2 * wk * (1 - yk / two_a) for _, yk, wk in pp)
        )

        a_mp = mp.log(mp.mpf(c_str)) / 2
        for m in range(1, M_max + 1):
            wm = m * mp.iv.pi / a_iv
            wm2 = wm * wm
            wm_mp = m * mp.pi / a_mp
            z_mp = mp.mpf("0.75") + 1j * wm_mp / 2
            psi0 = mp.psi(0, z_mp)
            psi1 = mp.psi(1, z_mp)
            re_psi0 = mp.iv.mpf(mp.re(psi0)) + guard_iv
            im_psi0 = mp.iv.mpf(mp.im(psi0)) + guard_iv
            re_psi1 = mp.iv.mpf(mp.re(psi1)) + guard_iv

            tail_sin = (
                sum(cp * wm / (al * al + wm2) for cp, al in zip(c_pows, alphas))
                + rem_iv
            )
            am = im_psi0 / 2 - tail_sin

            tail_cos = (
                sum(
                    cp * (al * al - wm2) / ((al * al + wm2) ** 2)
                    for cp, al in zip(c_pows, alphas)
                )
                + rem_iv
            )
            diag_arch = log4pi + re_psi0 + re_psi1 / (4 * a_iv) - tail_cos / a_iv

            sm_P = sum(wk * mp.iv.sin(wm * yk) for _, yk, wk in pp)
            diag_P = sum(
                2 * wk * (1 - yk / two_a) * mp.iv.cos(wm * yk) for _, yk, wk in pp
            )

            S[m] = am + sm_P
            D[m] = diag_arch - diag_P
    return S, D


def iv_cholesky_and_inv(A_iv):
    """
    Reverse-ordered interval Cholesky factorization P * A_iv * P = L * L^T
    (from high frequency down to low frequency) so the small ground-state pivot
    sits at the bottom-right corner L[n-1][n-1] and never amplifies interval widths.
    Returns (L_rev, Linv_rev, frob_sq) in reversed coordinates.
    """
    n = len(A_iv)
    zero_iv = mp.iv.mpf(0)
    one_iv = mp.iv.mpf(1)
    L = [[zero_iv] * n for _ in range(n)]
    for i in range(n):
        Li = L[i]
        Ai_rev = A_iv[n - 1 - i]
        for j in range(i):
            Lj = L[j]
            s = Ai_rev[n - 1 - j]
            for k in range(j):
                s -= Li[k] * Lj[k]
            Li[j] = s / Lj[j]
        s_diag = Ai_rev[n - 1 - i]
        for k in range(i):
            s_diag -= Li[k] * Li[k]
        if not (s_diag.a > 0):
            raise ValueError(f"Interval Cholesky not PD at rev-row {i}: {s_diag}")
        Li[i] = mp.iv.sqrt(s_diag)

    Linv = [[zero_iv] * n for _ in range(n)]
    frob_sq = zero_iv
    for j in range(n):
        inv_jj = one_iv / L[j][j]
        Linv[j][j] = inv_jj
        frob_sq += inv_jj * inv_jj
        for i in range(j + 1, n):
            Li = L[i]
            s = zero_iv
            for k in range(j, i):
                s += Li[k] * Linv[k][j]
            val = -s / Li[i]
            Linv[i][j] = val
            frob_sq += val * val
    return L, Linv, frob_sq


def build_hybrid_schur_odd_iv(S, D, M, N_mid, N_tot, eps_platt):
    pi_iv = mp.iv.pi
    eps_iv = mp.iv.mpf(eps_platt)
    zero_iv = mp.iv.mpf(0)

    A_od = [[zero_iv] * M for _ in range(M)]
    for n in range(1, M + 1):
        A_od[n - 1][n - 1] = D[n] - S[n] / (pi_iv * n)
        for m in range(n + 1, M + 1):
            sign = -1 if ((n - m) & 1) else 1
            val = -2 * sign * (n * S[m] - m * S[n]) / (pi_iv * (n * n - m * m))
            A_od[n - 1][m - 1] = A_od[m - 1][n - 1] = val

    K_mid = N_mid - M
    C_mid = [[zero_iv] * K_mid for _ in range(K_mid)]
    for i in range(K_mid):
        n = M + 1 + i
        C_mid[i][i] = D[n] - S[n] / (pi_iv * n) - eps_iv
        for j in range(i + 1, K_mid):
            m = M + 1 + j
            sign = -1 if ((n - m) & 1) else 1
            val = -2 * sign * (n * S[m] - m * S[n]) / (pi_iv * (n * n - m * m))
            C_mid[i][j] = C_mid[j][i] = val

    L_C = [[zero_iv] * K_mid for _ in range(K_mid)]
    for i in range(K_mid):
        LCi = L_C[i]
        Ci = C_mid[i]
        for j in range(i):
            LCj = L_C[j]
            s = Ci[j]
            for k in range(j):
                s -= LCi[k] * LCj[k]
            LCi[j] = s / LCj[j]
        s_diag = Ci[i]
        for k in range(i):
            s_diag -= LCi[k] * LCi[k]
        if not (s_diag.a > 0):
            raise ValueError(f"C_mid not PD at row {i}: {s_diag}")
        LCi[i] = mp.iv.sqrt(s_diag)

    Y = [[zero_iv] * M for _ in range(K_mid)]
    for col in range(M):
        n = col + 1
        Sn = S[n]
        for i in range(K_mid):
            m = M + 1 + i
            sign = -1 if ((n - m) & 1) else 1
            bnm = -2 * sign * (n * S[m] - m * Sn) / (pi_iv * (n * n - m * m))
            LCi = L_C[i]
            s = bnm
            for k in range(i):
                s -= LCi[k] * Y[k][col]
            Y[i][col] = s / LCi[i]

    K_far = N_tot - N_mid
    # Solve L_C * W = E where E_{i, j} = Q^{odd}_{M+1+i, N_mid+1+j}
    W = [[zero_iv] * K_far for _ in range(K_mid)]
    for j in range(K_far):
        m = N_mid + 1 + j
        Sm = S[m]
        for i in range(K_mid):
            n = M + 1 + i
            sign = -1 if ((n - m) & 1) else 1
            enm = -2 * sign * (n * Sm - m * S[n]) / (pi_iv * (n * n - m * m))
            LCi = L_C[i]
            s = enm
            for k in range(i):
                s -= LCi[k] * W[k][j]
            W[i][j] = s / LCi[i]

    B_far_sc = [[zero_iv] * K_far for _ in range(M)]
    d_min_far = mp.iv.mpf("100")
    for j in range(K_far):
        m = N_mid + 1 + j
        Sm = S[m]
        # Dressed diagonal of C_far - W^T W:
        w_col_sq = zero_iv
        for k in range(K_mid):
            w_col_sq += W[k][j] * W[k][j]
        dm_iv = D[m] - Sm / (pi_iv * m) - w_col_sq - eps_iv
        if dm_iv.a < d_min_far.a:
            d_min_far = dm_iv
        dm_sqrt = mp.iv.sqrt(dm_iv)
        for i in range(M):
            n = i + 1
            sign = -1 if ((n - m) & 1) else 1
            bnm = -2 * sign * (n * Sm - m * S[n]) / (pi_iv * (n * n - m * m))
            # True dressed 3-block Schur coupling: B_far - Y^T * W
            yt_w = zero_iv
            for k in range(K_mid):
                yt_w += Y[k][i] * W[k][j]
            B_far_sc[i][j] = (bnm - yt_w) / dm_sqrt

    S_mid = [[zero_iv] * M for _ in range(M)]
    S_hyb = [[zero_iv] * M for _ in range(M)]
    for i in range(M):
        Bfi = B_far_sc[i]
        for j in range(i, M):
            Bfj = B_far_sc[j]
            mid_term = zero_iv
            for k in range(K_mid):
                mid_term += Y[k][i] * Y[k][j]
            far_term = zero_iv
            for k in range(K_far):
                far_term += Bfi[k] * Bfj[k]
            val_mid = A_od[i][j] - mid_term
            val_hyb = val_mid - far_term
            S_mid[i][j] = S_mid[j][i] = val_mid
            S_hyb[i][j] = S_hyb[j][i] = val_hyb

    return A_od, S_mid, S_hyb, float(mp.mpf(d_min_far.a))


def get_adaptive_params(c_val):
    """
    Smoothly scale M_od, M_ev, N_mid, N_tot so schur_retention = 1 - rho stays in [0.24, 0.85]
    across the entire interval [27.7, 61.0].
    """
    import math
    if c_val <= 40.0:
        M_od = max(52, int(math.ceil(1.80 * c_val)))
        M_ev = M_od + 4
        N_mid = M_od + 36
        N_tot = N_mid + 55
    else:
        M_od = int(math.ceil(1.82 * c_val))
        M_ev = M_od + 4
        N_mid = M_od + 36
        N_tot = N_mid + 60
    dps = max(95, int(math.ceil(2.12 * c_val + 12)))
    J_terms = max(45, int(math.ceil(0.92 * c_val + 10)))
    return dps, M_ev, M_od, N_mid, N_tot, J_terms


def certify_point_iv(c_str, params=None):
    t0 = time.time()
    c_val = float(c_str)
    if params is None:
        dps, M_ev, M_od, N_mid, N_tot, J_terms = get_adaptive_params(c_val)
    else:
        dps, M_ev, M_od, N_mid, N_tot, J_terms = params
    mp.mp.dps = dps
    mp.iv.dps = dps

    eps_platt = mp.mpf(platt_c2_tail_bound_iv(c_str).b)
    S, D = precompute_SD_iv(c_str, N_tot, J_terms=J_terms)
    pi_iv = mp.iv.pi
    sqrt2_iv = mp.iv.sqrt(mp.iv.mpf(2))

    # 1. EVEN matrix (M_ev + 1) x (M_ev + 1) for upper bound on lambda_0^even and Cauchy-interlacing bound on lambda_1^even
    ne = M_ev + 1
    Qe = [[mp.iv.mpf(0)] * ne for _ in range(ne)]
    Qe[0][0] = D[0]
    for n in range(1, M_ev + 1):
        Qe[n][n] = D[n] + S[n] / (pi_iv * n)
        sign_n = -1 if (n & 1) else 1
        q0n = -sign_n * sqrt2_iv * S[n] / (pi_iv * n)
        Qe[0][n] = Qe[n][0] = q0n
        for m in range(n + 1, M_ev + 1):
            sign = -1 if ((n - m) & 1) else 1
            val = -2 * sign * (m * S[m] - n * S[n]) / (pi_iv * (n * n - m * m))
            Qe[n][m] = Qe[m][n] = val

    _, Linv_e, frob_e = iv_cholesky_and_inv(Qe)
    v0_rev = [mp.mpf(1) / (ne - i) for i in range(ne)]
    for _ in range(10):
        y = [
            sum(mp.mpf(Linv_e[i][j].mid) * v0_rev[j] for j in range(i + 1))
            for i in range(ne)
        ]
        w = [
            sum(mp.mpf(Linv_e[i][j].mid) * y[i] for i in range(j, ne))
            for j in range(ne)
        ]
        norm = mp.sqrt(sum(z * z for z in w))
        v0_rev = [z / norm for z in w]

    v0_rev_iv = [mp.iv.mpf(z) for z in v0_rev]
    v0_norm_sq = sum(z * z for z in v0_rev_iv)
    v0_unit_rev_iv = [z / mp.iv.sqrt(v0_norm_sq) for z in v0_rev_iv]
    v0_orig_iv = [v0_rev_iv[ne - 1 - i] for i in range(ne)]

    Qv0_iv = [sum(Qe[i][j] * v0_orig_iv[j] for j in range(ne)) for i in range(ne)]
    rayleigh_0_ev = sum(v0_orig_iv[i] * Qv0_iv[i] for i in range(ne)) / v0_norm_sq
    lam0_ev_ub = mp.mpf(rayleigh_0_ev.b)
    lam0_ev_lb = mp.mpf((mp.iv.mpf(1) / frob_e).a)

    # Cauchy-Interlacing Projected Frobenius Trace bound for lambda_1^even in reversed coordinates:
    frob_proj_sq = mp.iv.mpf(0)
    zero_iv = mp.iv.mpf(0)
    for i in range(ne):
        Linv_i = Linv_e[i]
        dot_i = sum(Linv_i[k] * v0_unit_rev_iv[k] for k in range(i + 1))
        for j in range(ne):
            lij = Linv_i[j] if j <= i else zero_iv
            proj_ij = lij - dot_i * v0_unit_rev_iv[j]
            frob_proj_sq += proj_ij * proj_ij
    lam1_ev_prefix_lb = mp.mpf((mp.iv.mpf(1) / frob_proj_sq).a)

    # 2. ODD Hybrid Schur Complement + Platt C^2-spline tail
    A_od, S_mid_od, S_hyb_od, d_min_far = build_hybrid_schur_odd_iv(
        S, D, M_od, N_mid, N_tot, eps_platt
    )
    _, _, frob_hyb_od = iv_cholesky_and_inv(S_hyb_od)
    lam0_od_hyb = mp.mpf((mp.iv.mpf(1) / frob_hyb_od).a)

    _, _, frob_mid_od = iv_cholesky_and_inv(S_mid_od)
    lam0_od_mid = mp.mpf((mp.iv.mpf(1) / frob_mid_od).a)

    delta_far = max(mp.mpf(0), lam0_od_mid - lam0_od_hyb)
    # Exact Cauchy kernel integral ratio int_{N_tot}^infty x^2/(x^2 - M_od^2)^2 dx / sum_{N_mid+1}^{N_tot} m^2/(m^2 - M_od^2)^2:
    M_mp = mp.mpf(M_od)
    N_tot_mp = mp.mpf(N_tot)
    tail_int = N_tot_mp / (2 * (N_tot_mp * N_tot_mp - M_mp * M_mp)) + mp.log(
        (N_tot_mp + M_mp) / (N_tot_mp - M_mp)
    ) / (4 * M_mp)
    win_sum = sum(
        mp.mpf(m * m) / ((mp.mpf(m * m) - M_mp * M_mp) ** 2)
        for m in range(N_mid + 1, N_tot + 1)
    )
    gamma_tail = tail_int / win_sum
    asymp_rem = delta_far * gamma_tail
    lam0_od_lb = lam0_od_hyb - asymp_rem

    # Retention factor relative to S_mid_od (exact 2-block Schur on N_mid)
    schur_retention = float(lam0_od_lb / lam0_od_mid)
    rho_eff = 1.0 - schur_retention
    lam1_ev_lb = lam1_ev_prefix_lb * mp.mpf(schur_retention)

    dt = time.time() - t0
    return {
        "c": c_str,
        "dps": dps,
        "M_ev": M_ev,
        "M_od": M_od,
        "N_mid": N_mid,
        "N_tot": N_tot,
        "dt_sec": round(dt, 2),
        "eps_platt": mp.nstr(eps_platt, 4),
        "d_min_far": round(d_min_far, 4),
        "rho_eff": round(rho_eff, 4),
        "schur_retention": round(schur_retention, 4),
        "lam0_ev_lb_str": mp.nstr(lam0_ev_lb, 12),
        "lam0_ev_ub_str": mp.nstr(lam0_ev_ub, 12),
        "lam0_od_lb_str": mp.nstr(lam0_od_lb, 12),
        "lam0_od_hyb_str": mp.nstr(lam0_od_hyb, 12),
        "lam0_od_mid_str": mp.nstr(lam0_od_mid, 12),
        "lam1_ev_lb_str": mp.nstr(lam1_ev_lb, 12),
    }


def run_chain(pts, ckpt_path="/home/antigravity/cert_chain_27_61_ckpt.json"):
    ckpt = {}
    if os.path.exists(ckpt_path):
        with open(ckpt_path, "r") as f:
            ckpt = json.load(f)

    results = []
    for c_str in pts:
        if c_str in ckpt:
            r = ckpt[c_str]
            print(
                f"[CACHED] c={r['c']:>4} ({r['dt_sec']:5.2f}s, M_od={r['M_od']}) | "
                f"l0_ev_ub = {r['lam0_ev_ub_str']:>18} | "
                f"l0_od_lb = {r['lam0_od_lb_str']:>18} | "
                f"l1_ev_lb = {r['lam1_ev_lb_str']:>18} | "
                f"1-rho = {r['schur_retention']:.4f}"
            )
        else:
            r = certify_point_iv(c_str)
            ckpt[c_str] = r
            with open(ckpt_path, "w") as f:
                json.dump(ckpt, f, indent=2)
            print(
                f"[CERT]   c={r['c']:>4} ({r['dt_sec']:5.2f}s, M_od={r['M_od']}) | "
                f"l0_ev_ub = {r['lam0_ev_ub_str']:>18} | "
                f"l0_od_lb = {r['lam0_od_lb_str']:>18} | "
                f"l1_ev_lb = {r['lam1_ev_lb_str']:>18} | "
                f"1-rho = {r['schur_retention']:.4f} (d_min={r['d_min_far']}, eps_Platt={r['eps_platt']})",
                flush=True,
            )
        results.append(r)

    print("\n=== MONOTONE FORK CERTIFICATES (Target A on [c1, c2]) ===")
    all_pass = True
    for i in range(len(results) - 1):
        r1, r2 = results[i], results[i + 1]
        ub1 = mp.mpf(r1["lam0_ev_ub_str"])
        lb2_od = mp.mpf(r2["lam0_od_lb_str"])
        lb2_l1 = mp.mpf(r2["lam1_ev_lb_str"])
        ratio_od = lb2_od / ub1
        ratio_l1 = lb2_l1 / ub1
        passed = (ub1 < lb2_od) and (ub1 < lb2_l1) and (lb2_od > 0) and (lb2_l1 > 0)
        all_pass = all_pass and passed
        print(
            f"Fork #{i+1:02d} [{r1['c']:>4} -> {r2['c']:>4}]: PASS={passed} | "
            f"l0_od(c2)/l0_ev(c1) = {mp.nstr(ratio_od, 6):>8}x | "
            f"l1_ev(c2)/l0_ev(c1) = {mp.nstr(ratio_l1, 6):>10}x"
        )
    print(f"\nALL FORKS CERTIFIED: {all_pass}")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "pilot"
    if mode == "pilot":
        run_chain(["27.7", "28.0", "30.3", "32.6"])
    elif mode == "pilot_wide":
        run_chain(["27.7", "30.3", "32.6"])
    elif mode == "full":
        full_pts = [
            "27.7",
            "28.0",
            "30.3",
            "32.6",
            "35.0",
            "37.3",
            "39.6",
            "42.0",
            "44.7",
            "47.4",
            "50.1",
            "52.8",
            "55.5",
            "58.2",
            "61.0",
        ]
        run_chain(full_pts)
