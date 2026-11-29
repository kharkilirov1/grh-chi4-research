#!/usr/bin/env python3
"""Reproducible verification for Round 4: finite convolution vanishing, non-squarefree a(n),
4-periodic / Fourier-Mobius bounds on v_k, and exact comparison on k = 3..8, D = N_k, 4*N_k, 16*N_k.

This script does NOT prove GRH(chi_4).
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def compute_exact_period_stats(ck: np.ndarray) -> tuple[float, float, float]:
    """Exact M_2(F_k), Fbar_k, and ||Phi_k||_inf in O(N^2 log N) via jump events on [0, 2]."""
    Nk1 = len(ck)
    Fbar = 0.5 * float(np.sum(ck))
    events: dict[float, float] = {0.0: 0.0, 2.0: 0.0}
    for j in range(1, Nk1 + 1):
        cj = float(ck[j - 1])
        if cj == 0.0:
            continue
        for m in range(1, 2 * j, 2):
            x = m / float(j)
            jump = cj if (m & 3) == 1 else -cj
            events[x] = events.get(x, 0.0) + jump
    xs = np.array(sorted(events.keys()), dtype=np.float64)
    jumps = np.array([events[x] for x in xs], dtype=np.float64)
    # Value of F_k on each open interval (xs[i], xs[i+1])
    F_vals = np.cumsum(jumps)[:-1]
    lens = xs[1:] - xs[:-1]
    M2 = 0.5 * float(np.sum((F_vals ** 2) * lens))
    Phi_nodes = np.concatenate([[0.0], np.cumsum((F_vals - Fbar) * lens)])
    assert abs(Phi_nodes[-1]) < 1e-11, f"Expected Phi_k(2)=0, got {Phi_nodes[-1]}"
    return M2, Fbar, float(np.max(np.abs(Phi_nodes)))


def main() -> int:
    bin_path = HERE / "round4_mat.bin"
    if len(sys.argv) > 1:
        bin_path = Path(sys.argv[1])
    if not bin_path.is_file():
        print(f"Missing {bin_path}; compile and run cross_gram_round4.c first.", file=sys.stderr)
        return 2

    k13 = json.loads((ROOT / "research/2026-11-29/spectral_and_blaschke_sync/high_k13_results.json").read_text(encoding="utf-8"))
    levels = {row["k"]: row for row in k13["levels"]}

    max_N, max_D = 1536, 12288
    raw = np.fromfile(bin_path, dtype=np.float64)
    G1536 = raw[: max_N * max_N].reshape((max_N, max_N))
    Cross = raw[max_N * max_N :].reshape((max_N, max_D))

    # 1. Sieve b(n), a(n) = (b * chi12)(n), verify non-squarefree formula & pointwise divisor bound
    mu = np.zeros(max_D + 1, dtype=np.int64)
    mu[1] = 1
    primes = []
    is_comp = np.zeros(max_D + 1, dtype=bool)
    for i in range(2, max_D + 1):
        if not is_comp[i]:
            primes.append(i)
            mu[i] = -1
        for p in primes:
            if i * p > max_D:
                break
            is_comp[i * p] = True
            if i % p == 0:
                mu[i * p] = 0
                break
            mu[i * p] = -mu[i]

    chi4 = np.array([0 if n % 2 == 0 else (1 if n % 4 == 1 else -1) for n in range(max_D + 1)], dtype=np.int64)
    chi12 = np.array([1 if n % 12 in (1, 11) else (-1 if n % 12 in (5, 7) else 0) for n in range(max_D + 1)], dtype=np.int64)
    b_arr = mu * chi4
    a_arr = np.zeros(max_D + 1, dtype=np.int64)
    for d in range(1, max_D + 1):
        if b_arr[d] != 0:
            for m in range(1, max_D // d + 1):
                a_arr[d * m] += b_arr[d] * chi12[m]

    assert a_arr[25] == 2 and a_arr[125] == -2 and a_arr[75] == 2 and a_arr[9] == 0
    divs = np.zeros(max_D + 1, dtype=np.int64)
    for d in range(1, max_D + 1):
        divs[d::d] += 1
    for n in range(1, max_D + 1):
        if n % 2 == 0:
            assert a_arr[n] == 0
        else:
            assert abs(a_arr[n]) <= divs[n]

    # 2. Verify finite convolution vanishing on x > 1/(D+1) for D = 24, 96, 384
    for D_test in [24, 96, 384]:
        for r in range(1, D_test + 1):
            s1 = sum(int(b_arr[d] * chi4[r // d]) for d in range(1, r + 1) if r % d == 0)
            sH = sum(int(a_arr[d] * chi4[r // d]) for d in range(1, r + 1) if r % d == 0)
            assert s1 == (1 if r == 1 else 0)
            assert sH == int(chi12[r])

    ns = np.arange(1, max_D + 1, dtype=np.float64)
    E1_prefix = 1.0 - (math.pi / 4.0) * np.cumsum(b_arr[1:] / ns)
    EH_prefix = (math.log(2.0 + math.sqrt(3.0)) / math.sqrt(3.0)) - (math.pi / 4.0) * np.cumsum(a_arr[1:] / ns)

    coeffs_1536 = {}
    gram_spectrum = []
    for k in range(3, 10):
        Nk = 3 << k
        stride = max_N // Nk
        idx = np.arange(stride - 1, max_N, stride)
        Gk = 0.5 * (G1536[np.ix_(idx, idx)] + G1536[np.ix_(idx, idx)].T)
        ev = np.linalg.eigvalsh(Gk)
        lam_min_bound = 1.0 / (6.0 * Nk * ((1.0 + 0.5 * math.log(Nk)) ** 2))
        assert ev[0] >= lam_min_bound
        gram_spectrum.append({
            "k": k, "N_k": Nk,
            "lam_min": float(ev[0]),
            "proved_lam_min_lower_bound": lam_min_bound,
            "lam_max": float(ev[-1]),
            "cond_2": float(ev[-1] / ev[0]),
        })
        v1_k = (math.pi / 4.0) * (np.arange(1, Nk + 1, dtype=np.float64) / float(Nk))
        alpha_k = np.linalg.solve(Gk, v1_k)
        assert abs((1.0 - float(np.dot(v1_k, alpha_k))) - levels[k]["delta"]) < 1e-9
        c_full = np.zeros(max_N, dtype=np.float64)
        c_full[idx] = alpha_k
        coeffs_1536[k] = c_full

    steps_out = []
    for k in range(3, 9):
        Nk = 3 << k
        Nk1 = 3 << (k + 1)
        c_1536 = coeffs_1536[k + 1] - coeffs_1536[k]
        ck = c_1536[np.arange(max_N // Nk1 - 1, max_N, max_N // Nk1)]
        M2, Fbar, Phi_inf = compute_exact_period_stats(ck)

        d_delta = levels[k]["delta"] - levels[k + 1]["delta"]
        d_eta = levels[k]["eta"] - levels[k + 1]["eta"]
        d_eps = levels[k]["eps"] - levels[k + 1]["eps"]
        denom_g = math.sqrt(levels[k]["delta"] * d_eps)

        bound_M2 = (24.0 / (math.pi ** 2)) * Nk * d_delta
        bound_Phi = (2.0 * math.sqrt(6.0) / math.pi) * math.sqrt(Nk * d_delta)
        bound_c2 = math.sqrt(6.0 * Nk1) * (1.0 + 0.5 * math.log(Nk1)) * math.sqrt(d_delta)
        bound_c1 = math.sqrt(6.0) * Nk1 * (1.0 + 0.5 * math.log(Nk1)) * math.sqrt(d_delta)
        assert M2 <= bound_M2 and Phi_inf <= bound_Phi and abs(Fbar) <= bound_Phi
        assert float(np.linalg.norm(ck)) <= bound_c2 and float(np.sum(np.abs(ck))) <= bound_c1

        e_k = c_1536 @ Cross
        max_orth_err = max(abs(float(e_k[n - 1])) for n in range(1, Nk + 1) if Nk % n == 0)
        assert max_orth_err < 1e-12

        be = b_arr[1 : Nk + 1] * e_k[:Nk]
        cutoffs = []
        for mult in [1, 4, 16]:
            D = mult * Nk
            R1 = d_delta - float(np.dot(b_arr[1 : D + 1], e_k[:D]))
            RH = d_eta - float(np.dot(a_arr[1 : D + 1], e_k[:D]))
            P2_1 = Fbar * float(E1_prefix[D - 1])
            P1_1 = R1 - P2_1
            P2_H = Fbar * float(EH_prefix[D - 1])
            P1_H = RH - P2_H
            b_osc_1_phi = (Nk * (16.0 + 5.0 * math.log(D)) / (6.0 * (D + 1.0))) * Phi_inf
            b_osc_1_explicit = (Nk * (16.0 + 5.0 * math.log(D)) / (6.0 * (D + 1.0))) * bound_Phi
            b_osc_H_explicit = (5.0 * Nk * ((3.8 + math.log(D)) ** 2) / (12.0 * (D + 1.0))) * bound_Phi
            b_tot_1_elem = bound_Phi * (0.5 * math.log(2.0)) + b_osc_1_explicit
            b_tot_H_elem = bound_Phi * (1.0 / (D + 1.0) + (3.0 + math.log(D)) / 4.0 + 1.0 / (4.0 * D)) + b_osc_H_explicit
            assert abs(P1_1) <= b_osc_1_phi <= b_osc_1_explicit
            assert abs(P1_H) <= b_osc_H_explicit
            assert abs(R1) <= b_tot_1_elem and abs(RH) <= b_tot_H_elem
            cutoffs.append({
                "D_over_Nk": mult,
                "D": D,
                "R1_exact": R1,
                "abs_R1_over_delta_step": abs(R1) / d_delta,
                "R1_mean_mode_Fbar_E1": P2_1,
                "R1_osc_exact": P1_1,
                "R1_osc_explicit_bound": b_osc_1_explicit,
                "R1_total_elementary_bound": b_tot_1_elem,
                "RH_exact": RH,
                "abs_RH_over_sqrt_delta_deps": abs(RH) / denom_g,
                "RH_mean_mode_Fbar_EH": P2_H,
                "RH_osc_exact": P1_H,
                "RH_osc_explicit_bound": b_osc_H_explicit,
                "RH_total_elementary_bound": b_tot_H_elem,
            })

        steps_out.append({
            "k": k, "N_k": Nk, "N_k1": Nk1,
            "delta_step": d_delta,
            "eta_step": d_eta,
            "sqrt_delta_deps": denom_g,
            "pos_sum_b_ek_at_Nk": float(np.sum(be[be > 0])),
            "neg_sum_b_ek_at_Nk": float(np.sum(be[be < 0])),
            "norm_ck_l2": float(np.linalg.norm(ck)),
            "proved_ck_l2_bound": bound_c2,
            "norm_ck_l1": float(np.sum(np.abs(ck))),
            "proved_ck_l1_bound": bound_c1,
            "Fbar_k": Fbar,
            "Phi_k_linf": Phi_inf,
            "proved_Phi_Fbar_bound": bound_Phi,
            "orthogonality_max_err": max_orth_err,
            "cutoffs": cutoffs,
        })

    out = {
        "date": "2026-11-29",
        "numerical_status": "diagnostic",
        "grh_proved": False,
        "a_non_squarefree_checks": {"a_25": int(a_arr[25]), "a_75": int(a_arr[75]), "a_125": int(a_arr[125]), "a_9": int(a_arr[9])},
        "gram_spectrum": gram_spectrum,
        "steps_k3_to_8": steps_out,
    }
    (HERE / "round4_truncation_results.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print("ROUND 4 TRUNCATION VERIFICATION PASSED (all explicit constants and bounds verified).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
