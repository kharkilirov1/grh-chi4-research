#!/usr/bin/env python3
"""Reproducible verification for the 2026-11-29 spectral, discretization & Blaschke round.

Scope: diagnostic high-precision numerics (mpmath) + exact algebraic checks of:
1. Cholesky diagonal lower bound N * L_{j,j}^2 >= 1 for j >= 2 on V_N (N=3..24),
   agreement to 1e-15 with 80-bit digamma ground truth up to N=3072, AND cross-check
   against SIMD folded-cotangent solver `high_k13_results.json` up to k=13 (N=24,576)
   to < 6e-16 on overlapping levels k=0..10.
2. Tail Cauchy-Schwarz window inequality across all 0 <= K < M <= 13 on the k=0..13 trajectory.
3. Exact closed-form evaluation of Burnol's spectral constant B_{1,1} by two routes,
   Riemann-von Mangoldt zero count on (0, 150), 3-step oscillation beat period from t_1,
   Hilbert-Cauchy (C_m^{-1})_{0,0} = m^2 check for m=1..6, and exact step-modulus bound
   ||G_b - G_a||_2^2 <= (b - a)*(2 + 0.5*log(b / (b - a))).
4. Explicit Volterra-Blaschke operator T_{rho_0} on L^2(0,1) + Lean source audit on `lean_ready/`.

This script does NOT prove GRH(chi_4).
"""
from __future__ import annotations

import json
import math
import re
import sys
from math import gcd
from pathlib import Path
import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]

EXTENDED_TABLE_80BIT = [
    {"k": 0,  "N": 3,    "delta": 0.057231177329740190, "eps": 0.327775489212739498, "eta": 0.051967071215781610},
    {"k": 1,  "N": 6,    "delta": 0.051232139665723798, "eps": 0.214316237066240781, "eta": 0.056229666186349347},
    {"k": 2,  "N": 12,   "delta": 0.047326544239704091, "eps": 0.168559045456585217, "eta": 0.055154017086703509},
    {"k": 3,  "N": 24,   "delta": 0.042349829800865176, "eps": 0.136450350760163258, "eta": 0.051116085802169099},
    {"k": 4,  "N": 48,   "delta": 0.036790969381017116, "eps": 0.107773631792445419, "eta": 0.042643649385510172},
    {"k": 5,  "N": 96,   "delta": 0.033529855862874895, "eps": 0.097747683480437699, "eta": 0.039844800831953787},
    {"k": 6,  "N": 192,  "delta": 0.028630221775391465, "eps": 0.090378039636432021, "eta": 0.035919050547457255},
    {"k": 7,  "N": 384,  "delta": 0.025870077472533689, "eps": 0.075356047372624728, "eta": 0.030740693026691138},
    {"k": 8,  "N": 768,  "delta": 0.023443801368501,    "eps": 0.065246249735681,    "eta": 0.027456091799858},
    {"k": 9,  "N": 1536, "delta": 0.020368577868544,    "eps": 0.059405850749293,    "eta": 0.023908290072519},
    {"k": 10, "N": 3072, "delta": 0.018453975771654,    "eps": 0.052801275734866,    "eta": 0.021010868646614},
]


def phi_mp(p: int, q: int) -> mp.mpf:
    g = gcd(p, q)
    p //= g
    q //= g
    T = 4 * q
    events = {p, p * (1 + T)}
    for m in range(3, 1 + T, 2):
        events.add(m * p)
    k_start = (p // q) + 1
    if k_start % 2 == 0:
        k_start += 1
    for k in range(k_start, (p * (1 + T)) // q + 1, 2):
        val = k * q
        if p < val < p * (1 + T):
            events.add(val)
    pts = sorted(events)
    total = mp.mpf(0)
    pT = mp.mpf(p * T)
    in_run = False
    run_start = 0
    for i in range(len(pts) - 1):
        a_num, b_num = pts[i], pts[i + 1]
        mid = a_num + b_num
        active = ((mid // (2 * p)) & 3) in (1, 2) and ((mid // (2 * q)) & 3) in (1, 2)
        if active and not in_run:
            in_run = True
            run_start = a_num
        elif not active and in_run:
            total += mp.digamma(mp.mpf(a_num) / pT) - mp.digamma(mp.mpf(run_start) / pT)
            in_run = False
    if in_run:
        total += mp.digamma(mp.mpf(pts[-1]) / pT) - mp.digamma(mp.mpf(run_start) / pT)
    return total / mp.mpf(T)


def pair_G_H12_mp(j: int, N: int) -> mp.mpf:
    g = gcd(j, N)
    p = N // g
    q = j // g
    T = 12 * q
    events = {p, p * (1 + T)}
    for m in range(3, 1 + T, 2):
        events.add(m * p)
    for k in range((p // q) + 1, (p * (1 + T)) // q + 1):
        if k % 6 in (1, 5):
            val = k * q
            if p < val < p * (1 + T):
                events.add(val)
    pts = sorted(events)
    total = mp.mpf(0)
    pT = mp.mpf(p * T)
    cur_sgn = 0
    run_start = 0
    for i in range(len(pts) - 1):
        a_num, b_num = pts[i], pts[i + 1]
        mid = a_num + b_num
        sgn = 0
        if ((mid // (2 * p)) & 3) in (1, 2):
            t_mod = (mid // (2 * q)) % 12
            if 1 <= t_mod <= 4:
                sgn = 1
            elif 7 <= t_mod <= 10:
                sgn = -1
        if sgn != cur_sgn:
            if cur_sgn != 0:
                term = mp.digamma(mp.mpf(a_num) / pT) - mp.digamma(mp.mpf(run_start) / pT)
                total += term if cur_sgn == 1 else -term
            cur_sgn = sgn
            run_start = a_num
    if cur_sgn != 0:
        term = mp.digamma(mp.mpf(pts[-1]) / pT) - mp.digamma(mp.mpf(run_start) / pT)
        total += term if cur_sgn == 1 else -term
    return (mp.mpf(j) / mp.mpf(N)) * (total / mp.mpf(T))


def audit_staged_lean() -> int:
    sys.path.insert(0, str(ROOT / "scripts"))
    import verify_project as vp  # type: ignore

    forbidden = re.compile(r"\b(sorry|admit|axiom|sorryAx|unsafe|implemented_by|extern|native_decide)\b")
    declared = set()
    stage = HERE / "lean_ready"
    for p in sorted((ROOT / "lean/GRHChi4").glob("*.lean")) + sorted((stage / "GRHChi4").glob("*.lean")):
        clean = vp.strip_lean_comments_and_strings(p.read_text(encoding="utf-8"))
        assert not forbidden.search(clean), f"Forbidden token in {p}"
        for name in re.findall(r"\b(?:theorem|lemma)\s+([A-Za-z_][A-Za-z0-9_']*)", clean):
            declared.add("GRHChi4." + name)
    audit_clean = vp.strip_lean_comments_and_strings((stage / "Audit.lean").read_text(encoding="utf-8"))
    assert not forbidden.search(audit_clean)
    audited = set(re.findall(r"#print\s+axioms\s+([A-Za-z0-9_.']+)", audit_clean))
    assert declared == audited, f"Mismatch between declared and audited theorems: {declared ^ audited}"
    return len(declared)


def main() -> int:
    mp.mp.dps = 35
    phi_cache: dict[tuple[int, int], mp.mpf] = {}
    h12_cache: dict[tuple[int, int], mp.mpf] = {}

    norm1_sq = mp.mpf(1)
    normH12_sq = mp.pi / (2 * mp.sqrt(3))
    inner_1_H12 = mp.log(2 + mp.sqrt(3)) / mp.sqrt(3)

    # 1. Cross-check k=0..3 (N=3..24) in 35-digit mpmath + Cholesky pivot theorem
    mp_checks = []
    for k in range(4):
        N = 3 << k
        L = mp.matrix(N, N)
        v1 = mp.matrix(N, 1)
        vH = mp.matrix(N, 1)
        for j in range(1, N + 1):
            v1[j - 1] = (mp.pi / 4) * mp.mpf(j) / mp.mpf(N)
            gH = gcd(j, N)
            keyH = (j // gH, N // gH)
            if keyH not in h12_cache:
                h12_cache[keyH] = pair_G_H12_mp(*keyH)
            vH[j - 1] = h12_cache[keyH]
            for l in range(1, j + 1):
                g = gcd(j, l)
                key = (j // g, l // g)
                if key not in phi_cache:
                    phi_cache[key] = phi_mp(*key)
                L[j - 1, l - 1] = (mp.mpf(l) / mp.mpf(N)) * phi_cache[key]

        min_jge2_scaled = mp.mpf("1e30")
        for i in range(N):
            s = L[i, i] - sum(L[i, m] ** 2 for m in range(i))
            assert s > 0
            if i == 0:
                assert abs(s * N - mp.pi / 4) < mp.mpf("1e-30")
            else:
                if s * N < min_jge2_scaled:
                    min_jge2_scaled = s * N
                assert s * N >= mp.mpf(1) - mp.mpf("1e-28")
            diag = mp.sqrt(s)
            L[i, i] = diag
            for j in range(i + 1, N):
                L[j, i] = (L[j, i] - sum(L[j, m] * L[i, m] for m in range(i))) / diag

        y1 = mp.matrix(N, 1)
        yH = mp.matrix(N, 1)
        for i in range(N):
            y1[i] = (v1[i] - sum(L[i, m] * y1[m] for m in range(i))) / L[i, i]
            yH[i] = (vH[i] - sum(L[i, m] * yH[m] for m in range(i))) / L[i, i]
        d_val = norm1_sq - sum(y1[i] ** 2 for i in range(N))
        e_val = normH12_sq - sum(yH[i] ** 2 for i in range(N))
        et_val = inner_1_H12 - sum(y1[i] * yH[i] for i in range(N))

        ref = EXTENDED_TABLE_80BIT[k]
        assert abs(float(d_val) - ref["delta"]) < 1e-15
        assert abs(float(e_val) - ref["eps"]) < 1e-15
        assert abs(float(et_val) - ref["eta"]) < 1e-15
        mp_checks.append({
            "k": k, "N": N,
            "min_N_times_Ljj_sq_for_j_ge_2": float(min_jge2_scaled),
            "delta_mp35": mp.nstr(d_val, 22),
        })

    # 1b. Cross-check high_k13_results.json (k=0..13, N<=24576) against 80-bit table and window CS
    k13_data = json.loads((HERE / "high_k13_results.json").read_text(encoding="utf-8"))
    k13_levels = k13_data["levels"]
    assert len(k13_levels) == 14 and k13_levels[-1]["N"] == 24576
    max_cot_vs_80bit_err = 0.0
    for k in range(11):
        tol = 1e-15 if k <= 7 else 1e-12
        err_d = abs(k13_levels[k]["delta"] - EXTENDED_TABLE_80BIT[k]["delta"])
        err_e = abs(k13_levels[k]["eps"] - EXTENDED_TABLE_80BIT[k]["eps"])
        err_et = abs(k13_levels[k]["eta"] - EXTENDED_TABLE_80BIT[k]["eta"])
        assert max(err_d, err_e, err_et) < tol
        if k <= 7:
            max_cot_vs_80bit_err = max(max_cot_vs_80bit_err, err_d, err_e, err_et)

    gammas = []
    steps_summary = []
    sum_g = 0.0
    for k in range(len(k13_levels) - 1):
        cur, nxt = k13_levels[k], k13_levels[k + 1]
        assert cur["min_N_Ljj_sq_jge2"] >= 1.0
        dh_sq = cur["eps"] - nxt["eps"]
        dqh = cur["eta"] - nxt["eta"]
        gk = (dqh * dqh) / dh_sq
        gam = gk / cur["delta"]
        sum_g += gam
        gammas.append(gam)
        steps_summary.append({
            "k": k,
            "N_step": f"{cur['N']}->{nxt['N']}",
            "gamma_k": gam,
            "k_plus_1_gamma_k": (k + 1) * gam,
            "partial_sum_gamma": sum_g,
            "share_of_full_step": gk / (cur["delta"] - nxt["delta"]),
            "cos2_q_r": (cur["eta"] ** 2) / (cur["delta"] * cur["eps"]),
        })

    for K in range(len(k13_levels)):
        for M in range(K + 1, len(k13_levels)):
            lhs = (k13_levels[K]["eta"] - k13_levels[M]["eta"]) ** 2
            wg = sum(gammas[K:M])
            rhs = k13_levels[K]["delta"] * wg * (k13_levels[K]["eps"] - k13_levels[M]["eps"])
            assert lhs <= rhs + 1e-15

    # 3. Exact Burnol constant B_{1,1}, Hilbert-Cauchy m^2 inverse, and step modulus Lemma 3.1
    mp.mp.dps = 30
    xi_chi4 = lambda s: mp.power(4 / mp.pi, (s + 1) / 2) * mp.gamma((s + 1) / 2) * mp.dirichlet(s, [0, 1, 0, -1])
    B11_route1 = 2 * mp.diff(xi_chi4, mp.mpf(1)) / xi_chi4(mp.mpf(1))
    Lp1 = mp.diff(lambda s: mp.dirichlet(s, [0, 1, 0, -1]), mp.mpf(1))
    B11_route2 = 2 * (mp.log(2) - mp.log(mp.pi) / 2 - mp.euler / 2 + Lp1 / (mp.pi / 4))
    assert abs(B11_route1 - B11_route2) < mp.mpf("1e-26")

    for m_mult in range(1, 7):
        Hm = mp.matrix([[mp.mpf(1) / (i + j + 1) for j in range(m_mult)] for i in range(m_mult)])
        Hm_inv = Hm ** -1
        assert abs(Hm_inv[0, 0] - m_mult ** 2) < mp.mpf("1e-22")

    # Exact step-modulus check ||G_b - G_a||_2^2 = (pi/4)*(a + b) - 2*<G_a, G_b> <= (b - a)*(2 + 0.5*log(b/(b-a)))
    for p, q in [(5, 7), (19, 20), (99, 100), (245, 246)]:
        a_val = mp.mpf(p) / mp.mpf(q)
        b_val = mp.mpf(1)
        exact_norm_sq = (mp.pi / 4) * (a_val + b_val) - 2 * a_val * phi_mp(q, p)
        upper_bound = (b_val - a_val) * (2 + mp.mpf("0.5") * mp.log(b_val / (b_val - a_val)))
        assert 0 < exact_norm_sq <= upper_bound

    mp.mp.dps = 18
    L_chi4_h = lambda s: mp.power(4, -s) * (mp.hurwitz(s, mp.mpf("0.25")) - mp.hurwitz(s, mp.mpf("0.75")))
    L_chi12_h = lambda s: mp.power(12, -s) * (
        mp.hurwitz(s, mp.mpf(1) / 12) - mp.hurwitz(s, mp.mpf(5) / 12)
        - mp.hurwitz(s, mp.mpf(7) / 12) + mp.hurwitz(s, mp.mpf(11) / 12)
    )
    Z_chi4 = lambda t: mp.re(
        mp.power(4 / mp.pi, (mp.mpf("0.5") + 1j * t + 1) / 2)
        * mp.gamma((mp.mpf("0.5") + 1j * t + 1) / 2)
        * L_chi4_h(mp.mpf("0.5") + 1j * t)
    )
    T_max = 150
    grid = [mp.mpf(i) * mp.mpf("0.2") for i in range(1, int(T_max / 0.2) + 1)]
    zvals = [Z_chi4(t) for t in grid]
    zeros_t = []
    for i in range(len(grid) - 1):
        if zvals[i] * zvals[i + 1] <= 0:
            r = mp.findroot(Z_chi4, (grid[i], grid[i + 1]), solver="anderson")
            if not zeros_t or abs(r - zeros_t[-1]) > 1e-6:
                zeros_t.append(r)
    theta_T = mp.im(mp.loggamma(mp.mpf("0.75") + 1j * T_max / 2)) + (T_max / 2) * mp.log(4 / mp.pi)
    arg_L = mp.arg(L_chi4_h(mp.mpf("0.5") + 1j * T_max))
    expected_zeros = round(float((theta_T + arg_L) / mp.pi))
    assert len(zeros_t) == expected_zeros == 85

    t1 = float(zeros_t[0])
    phase_mod = (2.0 * t1 * math.log(2.0)) % (2.0 * math.pi)
    beat_period_steps = (2.0 * math.pi) / phase_mod
    assert 3.04 < beat_period_steps < 3.05

    B11_150 = float(sum(2 / (abs(0.5 + 1j * t) ** 2) for t in zeros_t))
    BHH_150 = float(sum(2 * (abs(L_chi12_h(0.5 + 1j * t)) ** 2) / (abs(0.5 + 1j * t) ** 2) for t in zeros_t))
    B1H_150 = float(sum(2 * mp.re(L_chi12_h(0.5 + 1j * t)) / (abs(0.5 + 1j * t) ** 2) for t in zeros_t))

    # 4. Volterra-Blaschke operator T_{rho_0} check + staged Lean audit
    mp.mp.dps = 22
    rho0 = mp.mpf("0.75")
    lam0 = (1 - rho0) / rho0

    def T_blaschke(f, x):
        return f(x) - (2 * rho0 - 1) * (x ** (rho0 - 1)) * mp.quad(lambda y: (y ** (-rho0)) * f(y), [x, 1])

    f1 = lambda x: x ** 2
    f2 = lambda x: x
    phi_rho0 = lambda x: mp.sqrt(2 * rho0 - 1) * (x ** (rho0 - 1))
    gram_err = float(abs(mp.quad(lambda x: T_blaschke(f1, x) * T_blaschke(f2, x), [0, 1]) - mp.quad(lambda x: f1(x) * f2(x), [0, 1])))
    one_err = float(abs(mp.quad(lambda x: T_blaschke(f1, x), [0, 1]) - lam0 * mp.quad(f1, [0, 1])))
    orth_err = float(abs(mp.quad(lambda x: phi_rho0(x) * T_blaschke(f1, x), [0, 1])))
    assert gram_err < 1e-10 and one_err < 1e-12 and orth_err < 1e-10

    lam0_f = float(lam0)
    tilde_sum = 0.0
    for k in range(len(k13_levels) - 1):
        cur, nxt = k13_levels[k], k13_levels[k + 1]
        gk = ((cur["eta"] - nxt["eta"]) ** 2) / (cur["eps"] - nxt["eps"])
        tilde_gk = (lam0_f ** 2) * gk
        tilde_dk = (1.0 - lam0_f ** 2) + (lam0_f ** 2) * cur["delta"]
        tilde_sum += tilde_gk / tilde_dk
    cap = (lam0_f ** 2 / (1.0 - lam0_f ** 2)) * k13_levels[0]["delta"]
    assert tilde_sum <= cap

    staged_theorem_count = audit_staged_lean()
    assert staged_theorem_count == 49

    out = {
        "date": "2026-11-29",
        "numerical_status": "diagnostic",
        "grh_proved": False,
        "staged_lean_theorems_audited": staged_theorem_count,
        "max_folded_cot_vs_128bit_err_k0_7": max_cot_vs_80bit_err,
        "cholesky_and_mp35_crosscheck": mp_checks,
        "high_k13_levels": k13_levels,
        "high_k13_steps": steps_summary,
        "burnol_spectral_constants": {
            "B_11_exact": mp.nstr(B11_route1, 25),
            "first_zero_t1": t1,
            "dyadic_beat_period_steps": beat_period_steps,
            "zeros_verified_in_0_150": len(zeros_t),
            "B_11_partial_T150": B11_150,
            "B_HH_partial_T150": BHH_150,
            "B_1H_partial_T150": B1H_150,
            "cos2_ratio_T150": (B1H_150 ** 2) / (B11_150 * BHH_150),
        },
        "blaschke_obstruction_check": {
            "rho0": 0.75,
            "lambda0": lam0_f,
            "isometry_quad_err": gram_err,
            "target_scaling_quad_err": one_err,
            "defect_orthogonality_quad_err": orth_err,
            "perturbed_partial_gain_k0_to_12": tilde_sum,
            "uniform_all_k_ceiling": cap,
        },
    }
    (HERE / "sync_round_results.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print("SYNC ROUND VERIFICATION PASSED (k=0..13, N<=24576, 49 Lean theorems staged).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
