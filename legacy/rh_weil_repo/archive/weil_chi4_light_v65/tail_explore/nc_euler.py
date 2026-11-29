import mpmath as mp

mp.mp.dps = 50

def chi4(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True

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

def f_test(t):
    return mp.cos(mp.mpf("1.7") * t) + mp.mpf("0.3") * mp.sin(mp.mpf("2.9") * t) + mp.mpf("0.5") * t * t

print("=== 50-digit verification of noncommutative Caratheodory-Toeplitz & Euler identities ===")
for c_val in [14, 28, 36, 61]:
    c = mp.mpf(c_val)
    a = mp.log(c) / 2
    pts = [-a + (j + mp.mpf("0.5")) * (2 * a / 30) for j in range(30)]
    odds = [n for n in range(1, c_val + 1, 2)]
    b_coeffs = {n: mobius(n) * chi4(n) / mp.sqrt(n) for n in odds if mobius(n) != 0}
    l_coeffs = {n: chi4(n) / mp.sqrt(n) for n in odds}
    p_coeffs = {n: von_mangoldt(n) * chi4(n) / mp.sqrt(n) for n in odds if von_mangoldt(n) != 0}
    logs = {n: mp.log(n) for n in odds}

    # 1. Verify (I - z_p T_p^*) H_p (I - z_p T_p) = I - p^{-1} T_p^* T_p for primes p <= min(c, 13)
    max_hp_err = mp.mpf(0)
    for p in [3, 5, 7, 11, 13]:
        if p > c_val:
            continue
        zp = chi4(p) / mp.sqrt(p)
        lp = logs[p]
        powers = []
        pk, zpk = p, zp
        while pk <= c_val:
            powers.append((pk * 0 + len(powers) + 1, zpk))
            pk *= p
            zpk *= zp
        for t in pts:
            def eval_hp_g(s):
                if s < -a or s > a:
                    return mp.mpf(0)
                def g(u):
                    v = f_test(u)
                    if u - lp >= -a:
                        v -= zp * f_test(u - lp)
                    return v
                res = g(s)
                for k, zpk_val in powers:
                    u1 = s - k * lp
                    if -a <= u1 <= a:
                        res += zpk_val * g(u1)
                    u2 = s + k * lp
                    if -a <= u2 <= a:
                        res += zpk_val * g(u2)
                return res
            lhs = eval_hp_g(t) - zp * eval_hp_g(t + lp)
            rhs = f_test(t) - (f_test(t) / p if (t + lp <= a) else mp.mpf(0))
            max_hp_err = max(max_hp_err, abs(lhs - rhs))

    # 2. Verify B_c^* (L_c + L_c^* - I) B_c = I - X_c^* X_c
    # 3. Verify B_c^* P_c B_c = {M_t, B_c^* B_c} - 2 B_c^* M_t B_c
    # 4. Verify L_c P_c L_c^* = {M_t, L_c L_c^*} - 2 L_c M_t L_c^*
    max_euler_err = mp.mpf(0)
    max_bpb_err = mp.mpf(0)
    max_lpl_err = mp.mpf(0)

    for t in pts[::3]:
        # Precompute B f and B(M_t f) at needed shifted points? Direct triple sum is ~ 30*30*10 ops -> fast for 10 pts
        lhs_euler = mp.mpf(0)
        b_p_b = mp.mpf(0)
        mt_bb = mp.mpf(0)
        bb_mt = mp.mpf(0)
        two_b_mt_b = mp.mpf(0)

        for m, cm in b_coeffs.items():
            s = t + logs[m]
            if not (-a <= s <= a):
                continue
            # Bf(s), B(M_t f)(s)
            bf_s = mp.mpf(0)
            bmtf_s = mp.mpf(0)
            for r, cr in b_coeffs.items():
                v = s - logs[r]
                if -a <= v <= a:
                    fv = f_test(v)
                    bf_s += cr * fv
                    bmtf_s += cr * v * fv
            mt_bb += t * cm * bf_s
            bb_mt += cm * bmtf_s
            two_b_mt_b += 2 * cm * s * bf_s

            # (L_c + L_c^* - I)(B_c f)(s)
            mid_l = mp.mpf(0)
            for n, cn in l_coeffs.items():
                u1 = s - logs[n]
                if -a <= u1 <= a:
                    bf1 = mp.mpf(0)
                    for r, cr in b_coeffs.items():
                        v = u1 - logs[r]
                        if -a <= v <= a:
                            bf1 += cr * f_test(v)
                    mid_l += cn * bf1
                if n >= 3:
                    u2 = s + logs[n]
                    if -a <= u2 <= a:
                        bf2 = mp.mpf(0)
                        for r, cr in b_coeffs.items():
                            v = u2 - logs[r]
                            if -a <= v <= a:
                                bf2 += cr * f_test(v)
                        mid_l += cn * bf2
            lhs_euler += cm * mid_l

            # P_c(B_c f)(s)
            p_bf = mp.mpf(0)
            for k, ck in p_coeffs.items():
                u1 = s - logs[k]
                if -a <= u1 <= a:
                    bf1 = mp.mpf(0)
                    for r, cr in b_coeffs.items():
                        v = u1 - logs[r]
                        if -a <= v <= a:
                            bf1 += cr * f_test(v)
                    p_bf += ck * bf1
                u2 = s + logs[k]
                if -a <= u2 <= a:
                    bf2 = mp.mpf(0)
                    for r, cr in b_coeffs.items():
                        v = u2 - logs[r]
                        if -a <= v <= a:
                            bf2 += cr * f_test(v)
                    p_bf += ck * bf2
            b_p_b += cm * p_bf

        # I - X^* X
        xstar_x = mp.mpf(0)
        for m, cm in b_coeffs.items():
            if m == 1:
                continue
            s = t + logs[m]
            if not (-a <= s <= a):
                continue
            xf = mp.mpf(0)
            for r, cr in b_coeffs.items():
                if r == 1:
                    continue
                v = s - logs[r]
                if -a <= v <= a:
                    xf += (-cr) * f_test(v)
            xstar_x += (-cm) * xf
        rhs_euler = f_test(t) - xstar_x
        max_euler_err = max(max_euler_err, abs(lhs_euler - rhs_euler))
        max_bpb_err = max(max_bpb_err, abs(b_p_b - (mt_bb + bb_mt - two_b_mt_b)))

        # L_c P_c L_c^*
        l_p_l = mp.mpf(0)
        mt_ll = mp.mpf(0)
        ll_mt = mp.mpf(0)
        two_l_mt_l = mp.mpf(0)
        for m, cm in l_coeffs.items():
            s = t - logs[m]
            if not (-a <= s <= a):
                continue
            lf_s = mp.mpf(0)
            lmtf_s = mp.mpf(0)
            for r, cr in l_coeffs.items():
                v = s + logs[r]
                if -a <= v <= a:
                    fv = f_test(v)
                    lf_s += cr * fv
                    lmtf_s += cr * v * fv
            mt_ll += t * cm * lf_s
            ll_mt += cm * lmtf_s
            two_l_mt_l += 2 * cm * s * lf_s

            p_lf = mp.mpf(0)
            for k, ck in p_coeffs.items():
                u1 = s - logs[k]
                if -a <= u1 <= a:
                    lf1 = mp.mpf(0)
                    for r, cr in l_coeffs.items():
                        v = u1 + logs[r]
                        if -a <= v <= a:
                            lf1 += cr * f_test(v)
                    p_lf += ck * lf1
                u2 = s + logs[k]
                if -a <= u2 <= a:
                    lf2 = mp.mpf(0)
                    for r, cr in l_coeffs.items():
                        v = u2 + logs[r]
                        if -a <= v <= a:
                            lf2 += cr * f_test(v)
                    p_lf += ck * lf2
            l_p_l += cm * p_lf
        max_lpl_err = max(max_lpl_err, abs(l_p_l - (mt_ll + ll_mt - two_l_mt_l)))

    print(f"c={c_val:2d}: |H_p id| = {mp.nstr(max_hp_err, 4)}, |Euler id| = {mp.nstr(max_euler_err, 4)}, |BPB id| = {mp.nstr(max_bpb_err, 4)}, |LPL^* id| = {mp.nstr(max_lpl_err, 4)}")
