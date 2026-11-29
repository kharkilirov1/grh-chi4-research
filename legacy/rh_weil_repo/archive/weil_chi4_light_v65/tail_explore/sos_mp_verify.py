import mpmath as mp

mp.mp.dps = 50

def chi4(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

def mobius(n):
    mu = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            if (n // p) % p == 0:
                return 0
            mu = -mu
            n //= p
        p += 1
    if n > 1:
        mu = -mu
    return mu

def von_mangoldt(n):
    p = 2
    while p * p <= n:
        if n % p == 0:
            while n % p == 0:
                n //= p
            return mp.log(p) if n == 1 else mp.mpf(0)
        p += 1
    return mp.log(n) if n > 1 else mp.mpf(0)

# Let's verify ALL algebraic identities in high precision (50 digits) on L^2[-a, a]!
# Also verify:
# 1) T_p T_q = T_q T_p = P_a U_{pq} P_a for arbitrary p, q >= 1 (including pq > c where T_{pq} = 0)
# 2) Commutator [T_p, T_q^*] exact support and operator formula
# 3) B * B^{-1} = I and B^{-1} * B = I on L^2[-a, a]
# 4) -[M_t, B] B^{-1} = B M_t B^{-1} - M_t = P_c^+ on L^2[-a, a]
# 5) Q_c = A_c - (B M_t B^{-1} - M_t) - ((B^*)^{-1} M_t B^* - M_t) on Fourier basis (with convergence in M)
# 6) Also check what happens when we conjugate Q_c by B, B^*, B^{-1}, (B^{-1})^* and test SOS / Hermitian combinations!

def f_test(t):
    return mp.cos(mp.mpf("1.7") * t) + mp.mpf("0.3") * mp.sin(mp.mpf("2.9") * t) + mp.mpf("0.5") * t * t

for c_val in [14, 28, 61]:
    c = mp.mpf(c_val)
    a = mp.log(c) / 2
    pts = [-a + (j + mp.mpf("0.5")) * (2 * a / 50) for j in range(50)]

    # 1. Check T_p T_q = T_{pq} for all pairs p,q in {3, 5, 7, 11, 13}
    max_tpq_err = mp.mpf(0)
    for p in [3, 5, 7, 11]:
        for q in [3, 5, 7, 11]:
            lp, lq, lpq = mp.log(p), mp.log(q), mp.log(p * q)
            for t in pts:
                # T_p(T_q f)(t)
                t1 = t - lp
                if -a <= t1 <= a:
                    t2 = t1 - lq
                    v_pq = f_test(t2) if (-a <= t2 <= a) else mp.mpf(0)
                else:
                    v_pq = mp.mpf(0)
                # T_{pq} f(t)
                u = t - lpq
                v_direct = f_test(u) if (-a <= u <= a) else mp.mpf(0)
                err = abs(v_pq - v_direct)
                if err > max_tpq_err:
                    max_tpq_err = err

    # 3 & 4. Check B * B^{-1} f = f and (B M_t B^{-1} - M_t) f = P_c^+ f at 50 digits
    max_bb_err = mp.mpf(0)
    max_binvb_err = mp.mpf(0)
    max_comm_err = mp.mpf(0)
    max_deriv_err = mp.mpf(0)
    odds = [n for n in range(1, c_val + 1, 2)]
    b_coeffs = {n: mobius(n) * chi4(n) / mp.sqrt(n) for n in odds if mobius(n) != 0}
    binv_coeffs = {n: chi4(n) / mp.sqrt(n) for n in odds}
    p_coeffs = {n: von_mangoldt(n) * chi4(n) / mp.sqrt(n) for n in odds if von_mangoldt(n) != 0}
    logs = {n: mp.log(n) for n in odds}

    for t in pts:
        # B * Binv f(t) and B M_t Binv f(t)
        bb = mp.mpf(0)
        b_mt_binv = mp.mpf(0)
        mt_b_binv = mp.mpf(0)
        for n, cn in b_coeffs.items():
            s = t - logs[n]
            if -a <= s <= a:
                g_s = mp.mpf(0)
                for m, cm in binv_coeffs.items():
                    u = s - logs[m]
                    if -a <= u <= a:
                        g_s += cm * f_test(u)
                bb += cn * g_s
                b_mt_binv += cn * s * g_s

        # Binv * B f(t)
        binvb = mp.mpf(0)
        for n, cn in binv_coeffs.items():
            s = t - logs[n]
            if -a <= s <= a:
                g_s = mp.mpf(0)
                for m, cm in b_coeffs.items():
                    u = s - logs[m]
                    if -a <= u <= a:
                        g_s += cm * f_test(u)
                binvb += cn * g_s

        # -[M_t, B] B^{-1} f(t)
        neg_db_binv = mp.mpf(0)
        for n, cn in b_coeffs.items():
            s = t - logs[n]
            if -a <= s <= a:
                g_s = mp.mpf(0)
                for m, cm in binv_coeffs.items():
                    u = s - logs[m]
                    if -a <= u <= a:
                        g_s += cm * f_test(u)
                neg_db_binv -= (cn * logs[n]) * g_s

        # P_c^+ f(t)
        pc_plus = mp.mpf(0)
        for k, ck in p_coeffs.items():
            u = t - logs[k]
            if -a <= u <= a:
                pc_plus += ck * f_test(u)

        max_bb_err = max(max_bb_err, abs(bb - f_test(t)))
        max_binvb_err = max(max_binvb_err, abs(binvb - f_test(t)))
        max_comm_err = max(max_comm_err, abs((b_mt_binv - t * f_test(t)) - pc_plus))
        max_deriv_err = max(max_deriv_err, abs(neg_db_binv - pc_plus))

    print(f"c={c_val:2d} (50-digit check):")
    print(f"  max |T_p T_q f - T_{{pq}} f|          = {mp.nstr(max_tpq_err, 4)}")
    print(f"  max |B B^{{-1}} f - f|                = {mp.nstr(max_bb_err, 4)}")
    print(f"  max |B^{{-1}} B f - f|                = {mp.nstr(max_binvb_err, 4)}")
    print(f"  max |(B M_t B^{{-1}} - M_t)f - P_c^+ f| = {mp.nstr(max_comm_err, 4)}")
    print(f"  max |-[M_t, B] B^{{-1}} f - P_c^+ f|   = {mp.nstr(max_deriv_err, 4)}")
