r"""
build_q.py - Assemble S_m, D_m (using rigorous digamma_iv), odd and even matrices,
and the 3-block reduced matrix Qred for BOTH sectors with Taylor tail (KT=8,
exact 16x16 Gram G for Z < n <= Zmom, weighted Cauchy-Schwarz beyond Zmom,
Young eta=1e-3, rem*I) subtracted inside the matrix.

IMPORTANT RIGOR NOTE:
  mu_tail (the Loewner lower bound Q|_{n>N_mid} >= mu_tail * I) is taken as an
  INPUT ASSUMPTION parameter and is NOT proved by this module.
  All outputs dependent on mu_tail are labeled clearly as conditional on
  `mu_tail_assumed`.
"""

import time
import mpmath as mp

from digamma_iv import psi_0_1_3q_iv


def chi4(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def get_prime_powers_iv(c_str):
    c_val = float(c_str)
    primes = [
        3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
        67, 71, 73, 79, 83, 89, 97,
    ]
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


def precompute_SD_iv(c_str, M_max, N_D_max=None, J_terms=45):
    """
    Rigorous interval assembly of S_m(c) for m = 0..M_max and D_m(c) for m = 0..N_D_max
    (default N_D_max = M_max), using digamma_iv.psi_0_1_3q_iv instead of non-interval mp.psi.
    """
    if N_D_max is None:
        N_D_max = M_max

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

    log4pi = mp.iv.log(4 / mp.iv.pi)
    S = [mp.iv.mpf(0)] * (M_max + 1)
    D = [mp.iv.mpf(0)] * (N_D_max + 1)

    # m = 0
    re_psi0_0, _, re_psi1_0 = psi_0_1_3q_iv(mp.iv.mpf(0))
    tail_0 = sum(cp / (al * al) for cp, al in zip(c_pows, alphas)) + rem_iv
    D[0] = (
        log4pi
        + re_psi0_0
        + re_psi1_0 / (4 * a_iv)
        - tail_0 / a_iv
        - sum(2 * wk * (1 - yk / two_a) for _, yk, wk in pp)
    )

    pi_over_a = mp.iv.pi / a_iv

    for m in range(1, M_max + 1):
        wm = m * pi_over_a
        wm2 = wm * wm
        need_D = (m <= N_D_max)
        re_psi0, im_psi0, re_psi1 = psi_0_1_3q_iv(wm, im_only=(not need_D))

        tail_sin = (
            sum(cp * wm / (al * al + wm2) for cp, al in zip(c_pows, alphas))
            + rem_iv
        )
        am = im_psi0 / 2 - tail_sin
        sm_P = sum(wk * mp.iv.sin(wm * yk) for _, yk, wk in pp)
        S[m] = am + sm_P

        if need_D:
            tail_cos = (
                sum(
                    cp * (al * al - wm2) / ((al * al + wm2) ** 2)
                    for cp, al in zip(c_pows, alphas)
                )
                + rem_iv
            )
            diag_arch = log4pi + re_psi0 + re_psi1 / (4 * a_iv) - tail_cos / a_iv
            diag_P = sum(
                2 * wk * (1 - yk / two_a) * mp.iv.cos(wm * yk) for _, yk, wk in pp
            )
            D[m] = diag_arch - diag_P

    return S, D


def build_odd_matrix_iv(S, D, N):
    """Build N x N odd-sector matrix Q^{odd}_{1..N, 1..N} (row i corresponds to m = i+1)."""
    pi_iv = mp.iv.pi
    zero_iv = mp.iv.mpf(0)
    Q = [[zero_iv] * N for _ in range(N)]
    for n in range(1, N + 1):
        Q[n - 1][n - 1] = D[n] - S[n] / (pi_iv * n)
        for m in range(n + 1, N + 1):
            sign = -1 if ((n - m) & 1) else 1
            val = -2 * sign * (n * S[m] - m * S[n]) / (pi_iv * (n * n - m * m))
            Q[n - 1][m - 1] = Q[m - 1][n - 1] = val
    return Q


def build_even_matrix_iv(S, D, N):
    """Build (N+1) x (N+1) even-sector matrix Q^{even}_{0..N, 0..N}."""
    pi_iv = mp.iv.pi
    sqrt2_iv = mp.iv.sqrt(mp.iv.mpf(2))
    zero_iv = mp.iv.mpf(0)
    ne = N + 1
    Q = [[zero_iv] * ne for _ in range(ne)]
    Q[0][0] = D[0]
    for n in range(1, N + 1):
        Q[n][n] = D[n] + S[n] / (pi_iv * n)
        sign_n = -1 if (n & 1) else 1
        q0n = -sign_n * sqrt2_iv * S[n] / (pi_iv * n)
        Q[0][n] = Q[n][0] = q0n
        for m in range(n + 1, N + 1):
            sign = -1 if ((n - m) & 1) else 1
            val = -2 * sign * (m * S[m] - n * S[n]) / (pi_iv * (n * n - m * m))
            Q[n][m] = Q[m][n] = val
    return Q


def sup_S_tail_bound_iv(c_str, Z_start):
    """
    Rigorous upper bound S_sup >= sup_{n > Z_start} |S_n(c)|.
    Uses:
      S_n = Im psi(3/4 + i w_n/2)/2 - tail_sin(w_n) + sum_k W_k sin(w_n y_k).
    For w > 0:
      Im psi(3/4 + i w/2) = sum_{j=0}^\infty (w/2) / ((j+3/4)^2 + (w/2)^2)
                          <= (w/2)/((3/4)^2 + (w/2)^2) + pi/2 <= 2/w + pi/2,
    so Im psi / 2 <= pi/4 + 1/w.
    And |tail_sin(w)| <= exp(-1.5 * 2a) / ((1 - exp(-2*2a)) * w).
    Returns an interval upper bound (mp.iv.mpf(ub.b)).
    """
    c_iv = mp.iv.mpf(c_str)
    a_iv = mp.iv.log(c_iv) / 2
    two_a = 2 * a_iv
    pp = get_prime_powers_iv(c_str)

    w_min = (Z_start + 1) * mp.iv.pi / a_iv
    im_half_ub = mp.iv.pi / 4 + 1 / w_min
    tail_sin_ub = mp.iv.exp(-mp.iv.mpf("1.5") * two_a) / ((1 - mp.iv.exp(-2 * two_a)) * w_min)
    prime_ub = sum(abs(wk) for _, _, wk in pp)
    total = im_half_ub + tail_sin_ub + prime_ub
    return mp.iv.mpf(total.b)


def _sum_inv_n_gt_Z(p, Z_start):
    """
    Rigorous upper bound on sum_{n > Z_start} n^{-p} for integer p >= 2:
      sum_{n = Z_start + 1}^\infty n^{-p} <= int_{Z_start}^\infty x^{-p} dx = Z_start^{-(p-1)} / (p - 1).
    """
    Z_iv = mp.iv.mpf(Z_start)
    return mp.iv.mpf(((Z_iv ** (-(p - 1))) / (p - 1)).b)


def assemble_qred_components_iv(
    c_str,
    sector,
    N_mid,
    Z,
    Zmom,
    mu_tail,
    KT=8,
    eta="1e-3",
    J_terms=45,
    S=None,
    D=None,
):
    """
    Build all exact/rigorous components for the 3-block Schur-reduced matrix Qred
    for sector in {'odd', 'even'} under the ASSUMPTION Q|_{n>N_mid} >= mu_tail * I:

      Qred = Q_unred
             - (1/mu_tail) * B_exact * B_exact^T
             - ((1+eta)/mu_tail) * V * M_gram * V^T
             - rem_diag * I

    where:
      - Q_unred is the finite (N_mid x N_mid) odd or ((N_mid+1) x (N_mid+1)) even matrix.
      - B_exact has columns for n = N_mid+1 .. Z (length K_exact = Z - N_mid).
      - V has 2*KT = 16 columns corresponding to Taylor expansion up to order KT=8:
          1/(n^2 - m^2) = sum_{k=0}^{KT-1} m^{2k}/n^{2k+2} + m^{2KT}/(n^{2KT}(n^2 - m^2)).
      - M_gram = G_exact + D_cs, where:
          G_exact = sum_{n=Z+1}^{Zmom} c_n c_n^T   (exact 16x16 Gram matrix),
          D_cs    = (sum_r w_r) * diag(C_r / w_r)  (weighted Cauchy-Schwarz tail bound for n > Zmom),
            with C_r >= sum_{n > Zmom} c_{n,r}^2 and optimal weights w_r = sqrt(C_r * ||V_{:,r}||^2).
      - rem_diag = ((1 + 1/eta) / mu_tail) * sum_{m<=N_mid, n>Z} R_{mn}^2_ub.

    Returns a dict with Q_unred, B_exact, V, M_gram, inv_mu, coeff_tay, rem_diag, and diagnostics.
    """
    assert sector in ("odd", "even")
    assert Z >= N_mid and Zmom >= Z
    t0 = time.time()

    if S is None or D is None:
        S, D = precompute_SD_iv(c_str, M_max=Zmom, N_D_max=N_mid, J_terms=J_terms)

    pi_iv = mp.iv.pi
    two_over_pi = 2 / pi_iv
    sqrt2_iv = mp.iv.sqrt(mp.iv.mpf(2))
    mu_iv = mp.iv.mpf(mu_tail)
    inv_mu = 1 / mu_iv
    eta_iv = mp.iv.mpf(eta)
    coeff_tay = (1 + eta_iv) / mu_iv
    coeff_rem = (1 + 1 / eta_iv) / mu_iv
    zero_iv = mp.iv.mpf(0)

    if sector == "odd":
        Q_unred = build_odd_matrix_iv(S, D, N_mid)
        dim = N_mid
        m_start = 1
    else:
        Q_unred = build_even_matrix_iv(S, D, N_mid)
        dim = N_mid + 1
        m_start = 0

    # 1. Exact columns B_exact for n = N_mid + 1 .. Z
    K_exact = Z - N_mid
    B_exact = [[zero_iv] * K_exact for _ in range(dim)]
    for col_idx, n in enumerate(range(N_mid + 1, Z + 1)):
        Sn = S[n]
        if sector == "even":
            sign_n = -1 if (n & 1) else 1
            B_exact[0][col_idx] = -sign_n * sqrt2_iv * Sn / (pi_iv * n)
        for m in range(1, N_mid + 1):
            row_idx = (m - 1) if sector == "odd" else m
            sign = -1 if ((n - m) & 1) else 1
            if sector == "odd":
                val = -2 * sign * (n * S[m] - m * Sn) / (pi_iv * (n * n - m * m))
            else:
                val = -2 * sign * (m * S[m] - n * Sn) / (pi_iv * (n * n - m * m))
            B_exact[row_idx][col_idx] = val

    # 2. Taylor factor V (dim x 2*KT) and exact vectors c_n (Z < n <= Zmom)
    # Odd:
    #   b_{m,n} = sum_{k=0}^{KT-1} [ -(2/pi)(-1)^m m^{2k} S_m ] * [ (-1)^n / n^{2k+1} ]
    #           + sum_{k=0}^{KT-1} [ +(2/pi)(-1)^m m^{2k+1}    ] * [ (-1)^n S_n / n^{2k+2} ] + R_{mn}
    # Even:
    #   b_{0,n} = -sqrt(2)/pi * (-1)^n S_n / n   (exact, matches k=0 of Type A if V_{0,0} = -sqrt(2)/pi, others 0!)
    #   b_{m,n} = sum_{k=0}^{KT-1} [ +(2/pi)(-1)^m m^{2k}     ] * [ (-1)^n S_n / n^{2k+1} ]
    #           + sum_{k=0}^{KT-1} [ -(2/pi)(-1)^m m^{2k+1} S_m ] * [ (-1)^n / n^{2k+2} ] + R_{mn}
    K_tay = 2 * KT
    V = [[zero_iv] * K_tay for _ in range(dim)]
    for m in range(m_start, N_mid + 1):
        row_idx = (m - 1) if sector == "odd" else m
        if m == 0:
            V[row_idx][0] = -sqrt2_iv / pi_iv
            continue
        sign_m = -1 if (m & 1) else 1
        m_iv = mp.iv.mpf(m)
        m2_iv = m_iv * m_iv
        m_2k = mp.iv.mpf(1)
        for k in range(KT):
            m_2kp1 = m_2k * m_iv
            if sector == "odd":
                V[row_idx][k] = -two_over_pi * sign_m * m_2k * S[m]
                V[row_idx][KT + k] = two_over_pi * sign_m * m_2kp1
            else:
                V[row_idx][k] = two_over_pi * sign_m * m_2k
                V[row_idx][KT + k] = -two_over_pi * sign_m * m_2kp1 * S[m]
            m_2k *= m2_iv

    # Exact 16x16 Gram matrix G = sum_{n=Z+1}^{Zmom} c_n c_n^T
    G_exact = [[zero_iv] * K_tay for _ in range(K_tay)]
    for n in range(Z + 1, Zmom + 1):
        sign_n = -1 if (n & 1) else 1
        Sn = S[n]
        inv_n = mp.iv.mpf(1) / n
        inv_n2 = inv_n * inv_n
        c_n = [zero_iv] * K_tay
        p_odd = inv_n  # n^{-(2k+1)}
        for k in range(KT):
            p_even = p_odd * inv_n  # n^{-(2k+2)}
            if sector == "odd":
                c_n[k] = sign_n * p_odd
                c_n[KT + k] = sign_n * Sn * p_even
            else:
                c_n[k] = sign_n * Sn * p_odd
                c_n[KT + k] = sign_n * p_even
            p_odd *= inv_n2
        for i in range(K_tay):
            ci = c_n[i]
            for j in range(i, K_tay):
                G_exact[i][j] += ci * c_n[j]
    for i in range(K_tay):
        for j in range(i):
            G_exact[i][j] = G_exact[j][i]

    # 3. Tail n > Zmom of sum c_n c_n^T via weighted diagonal Cauchy-Schwarz:
    # sum_{n > Zmom} c_n c_n^T <= (sum_r w_r) * diag(C_r / w_r)
    # where C_r >= sum_{n > Zmom} c_{n,r}^2.
    S_sup_Zmom = sup_S_tail_bound_iv(c_str, Zmom)
    S_sup_Zmom_sq = S_sup_Zmom * S_sup_Zmom
    C_r = [zero_iv] * K_tay
    for k in range(KT):
        s_odd = _sum_inv_n_gt_Z(4 * k + 2, Zmom)
        s_even = _sum_inv_n_gt_Z(4 * k + 4, Zmom)
        if sector == "odd":
            C_r[k] = s_odd
            C_r[KT + k] = S_sup_Zmom_sq * s_even
        else:
            C_r[k] = S_sup_Zmom_sq * s_odd
            C_r[KT + k] = s_even

    # Compute column norms ||V[:, r]||^2 to choose optimal positive weights w_r
    V_norm_sq = [zero_iv] * K_tay
    for r in range(K_tay):
        s_col = zero_iv
        for i in range(dim):
            s_col += V[i][r] * V[i][r]
        V_norm_sq[r] = s_col

    # Choose concrete point weights w_r (exact positive intervals):
    # w_r = mid(sqrt(C_r * V_norm_sq))
    w_r = []
    for r in range(K_tay):
        val = mp.iv.sqrt(C_r[r] * V_norm_sq[r])
        w_pt = mp.iv.mpf(mp.mpf(val.mid))
        if not (w_pt.a > 0):
            w_pt = mp.iv.mpf(1)
        w_r.append(w_pt)
    sum_w = sum(w_r)

    M_gram = [row[:] for row in G_exact]
    cs_diag = []
    for r in range(K_tay):
        d_r = sum_w * C_r[r] / w_r[r]
        cs_diag.append(d_r)
        M_gram[r][r] += d_r

    # 4. Remainder bound: sum_{m<=N_mid, n>Z} R_{mn}^2
    # For odd (m >= 1):
    #   R_{mn} = -2 (-1)^{n-m} (n S_m - m S_n) / pi * m^{2KT} / (n^{2KT} (n^2 - m^2))
    #   |R_{mn}| <= (2/pi) * m^{2KT} * (n |S_m| + m S_sup_Z) / (n^{2KT} (n^2 - m^2))
    # For even (m >= 1; recall m=0 has R_{0n} = 0!):
    #   |R_{mn}| <= (2/pi) * m^{2KT} * (m |S_m| + n S_sup_Z) / (n^{2KT} (n^2 - m^2))
    # Let's bound sum_{n>Z} R_{mn}^2 rigorously:
    # Note that for n >= Z+1 and m <= N_mid:
    #   (n |S_m| + m S_sup) / (n^2 - m^2) <= n (|S_m| + (m/Z) S_sup) / (n^2 - m^2)  [or split into a_m / (n (n^2-m^2))...]
    # Even tighter & simpler:
    # For odd:
    #   |n S_m - m S_n| <= n |S_m| + m S_sup_Z
    #   R_{mn}^2 <= (4/pi^2) * m^{4KT} * (n |S_m| + m S_sup_Z)^2 / (n^{4KT} (n^2 - m^2)^2)
    #   Since m <= N_mid < Z < n:
    #     (n^2 - m^2) = n^2 * (1 - (m/n)^2) >= n^2 * (1 - (m/(Z+1))^2)
    #     and (n |S_m| + m S_sup_Z) <= n * (|S_m| + (m/(Z+1)) * S_sup_Z).
    #   Wait: let's check how tight that is!
    #   (n / (n^2 - m^2))^2 <= 1 / (n^2 * (1 - (m/(Z+1))^2)^2)!
    #   So sum_{n>Z} R_{mn}^2 <= (4/pi^2) * (m^{4KT} / (1 - (m/(Z+1))^2)^2) * (|S_m| + m/(Z+1) S_sup_Z)^2 * sum_{n>Z} n^{-(4KT+2)}!
    #   Let's check at m=1100, Z=1500: (1 - (1100/1501)^2)^-2 = (1 - 0.5371)^-2 = 4.67,
    #   and sum_{n>1500} n^{-34} <= 1500^{-33}/33.
    #   Even tighter: split n in (Z, Zmom] vs n > Zmom! Or just compute exact upper bound for n in (Z, Z+200] + integral for n > Z+200!
    #   With 200 exact terms + tail integral, there is essentially ZERO overestimation!
    S_sup_Z = sup_S_tail_bound_iv(c_str, Z)
    Z_split = Z + 250
    S_sup_Zsplit = sup_S_tail_bound_iv(c_str, Z_split)
    inv_n_tail_4kp2 = _sum_inv_n_gt_Z(4 * KT + 2, Z_split)
    Zp1 = mp.iv.mpf(Z_split + 1)

    two_over_pi_sq = two_over_pi * two_over_pi
    sum_R_sq = zero_iv
    for m in range(1, N_mid + 1):
        m_iv = mp.iv.mpf(m)
        m_2KT = m_iv ** (2 * KT)
        m_4KT = m_2KT * m_2KT
        abs_Sm = abs(S[m])
        # Exact sum for n = Z + 1 .. min(Z_split, Zmom) (if Z_split <= Zmom we even have S[n], else use S_sup_Z)
        for n in range(Z + 1, Z_split + 1):
            n_iv = mp.iv.mpf(n)
            Sn_bound = abs(S[n]) if n <= Zmom else S_sup_Z
            if sector == "odd":
                num_mn = n_iv * abs_Sm + m_iv * Sn_bound
            else:
                num_mn = m_iv * abs_Sm + n_iv * Sn_bound
            den_mn = (n_iv ** (2 * KT)) * (n_iv * n_iv - m_iv * m_iv)
            r_ub = two_over_pi * m_2KT * num_mn / den_mn
            sum_R_sq += r_ub * r_ub

        # Tail n > Z_split:
        ratio_m = m_iv / Zp1
        one_minus_r2 = 1 - ratio_m * ratio_m
        if sector == "odd":
            c_m = abs_Sm + ratio_m * S_sup_Zsplit
        else:
            c_m = ratio_m * abs_Sm + S_sup_Zsplit
        tail_m = two_over_pi_sq * m_4KT * (c_m * c_m) / (one_minus_r2 * one_minus_r2) * inv_n_tail_4kp2
        sum_R_sq += tail_m

    rem_diag = coeff_rem * mp.iv.mpf(sum_R_sq.b)

    info = {
        "c": c_str,
        "sector": sector,
        "dim": dim,
        "N_mid": N_mid,
        "Z": Z,
        "Zmom": Zmom,
        "KT": KT,
        "eta": eta,
        "mu_tail_assumed": str(mu_tail),
        "S_sup_Z": float(mp.mpf(S_sup_Z.b)),
        "S_sup_Zmom": float(mp.mpf(S_sup_Zmom.b)),
        "sum_R_sq_ub": float(mp.mpf(sum_R_sq.b)),
        "rem_diag_ub": float(mp.mpf(rem_diag.b)),
        "cs_trace_ub": float(mp.mpf((sum(cs_diag[r] * V_norm_sq[r] for r in range(K_tay)) * coeff_tay).b)),
        "dt_assemble_sec": round(time.time() - t0, 3),
    }

    return {
        "Q_unred": Q_unred,
        "B_exact": B_exact,
        "V": V,
        "M_gram": M_gram,
        "inv_mu": inv_mu,
        "coeff_tay": coeff_tay,
        "rem_diag": rem_diag,
        "S": S,
        "D": D,
        "info": info,
    }


def materialize_qred_iv(comp):
    """
    Pure-Python (mp.iv) materialization of Qred from assemble_qred_components_iv.
    Best for small/medium sizes (e.g. N_mid <= 150) when validating against pure Python Cholesky.
    """
    Q_unred = comp["Q_unred"]
    B_exact = comp["B_exact"]
    V = comp["V"]
    M_gram = comp["M_gram"]
    inv_mu = comp["inv_mu"]
    coeff_tay = comp["coeff_tay"]
    rem_diag = comp["rem_diag"]

    N = len(Q_unred)
    K_exact = len(B_exact[0]) if N > 0 else 0
    K_tay = len(V[0]) if N > 0 else 0
    zero_iv = mp.iv.mpf(0)

    # W = V * M_gram
    W = [[zero_iv] * K_tay for _ in range(N)]
    for i in range(N):
        Vi = V[i]
        for c in range(K_tay):
            s = zero_iv
            for r in range(K_tay):
                s += Vi[r] * M_gram[r][c]
            W[i][c] = s

    Qred = [[zero_iv] * N for _ in range(N)]
    for i in range(N):
        Bi = B_exact[i]
        Wi = W[i]
        for j in range(i, N):
            Bj = B_exact[j]
            Vj = V[j]
            s1 = zero_iv
            for r in range(K_exact):
                s1 += Bi[r] * Bj[r]
            s2 = zero_iv
            for r in range(K_tay):
                s2 += Wi[r] * Vj[r]
            val = Q_unred[i][j] - inv_mu * s1 - coeff_tay * s2
            if i == j:
                val -= rem_diag
            Qred[i][j] = Qred[j][i] = val
    return Qred
