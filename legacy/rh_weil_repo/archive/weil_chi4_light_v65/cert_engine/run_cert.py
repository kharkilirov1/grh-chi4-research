"""
run_cert.py - Fixed certificate pipeline for:
  - c = 25.21: UB(lam0_even) via interval Rayleigh quotient on unreduced even matrix
  - c = 28.0:  LB(lam0_odd) and LB(lam1_even) from 3-block Qred (N_mid ~ 1100, Z=1500, Zmom=8000)
               with mu_tail assumed in {0.5, 1.0, 1.5}.

IMPORTANT RIGOR NOTE:
  mu_tail (the Loewner bound Q|_{n>N_mid} >= mu_tail * I) is NOT proved here.
  It is passed as an explicit symbolic assumption parameter, and all outputs
  label it clearly as conditional on `mu_tail_assumed`.
"""

import json
import os
import sys
import time
import mpmath as mp

sys.path.insert(0, "/home/antigravity/cert_engine")
from build_q import precompute_SD_iv, build_even_matrix_iv, assemble_qred_components_iv
from iv_bridge import run_iv_engine, run_qred_c_engine

SCRATCH = "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/cbd59141-1f6b-4dbb-a778-b0178bd215ac/scratch"


def certify_c25_21_ub(N_ev=1100, dps=100, P=350, J_terms=45):
    """
    Compute rigorous UB(lam0_even(25.21)) from the unreduced finite even matrix
    Q^{even}_{0..N_ev, 0..N_ev} via min-max (interval Rayleigh quotient of trial vector).
    Note: UB(lam0_even) on the unreduced finite matrix does NOT depend on mu_tail!
    """
    mp.mp.dps = dps
    mp.iv.dps = dps
    t0 = time.time()
    S, D = precompute_SD_iv("25.21", M_max=N_ev, N_D_max=N_ev, J_terms=J_terms)
    t_sd = time.time() - t0
    Qe = build_even_matrix_iv(S, D, N_ev)
    t_mat = time.time() - t0 - t_sd

    t1 = time.time()
    res = run_iv_engine(Qe, P=P, mode=5, scratch_dir=SCRATCH)
    t_c = time.time() - t1

    lam0_ev_ub = mp.mpf(res["rayleigh"].b)
    lam0_ev_lb_fin = mp.mpf(res["inv_frob_sq"].a)
    lam1_ev_lb_fin = mp.mpf(res["inv_proj_frob_sq"].a)
    return {
        "c": "25.21",
        "N_ev": N_ev,
        "dps": dps,
        "P": P,
        "lam0_ev_ub_str": mp.nstr(lam0_ev_ub, 16),
        "lam0_ev_lb_unred_str": mp.nstr(lam0_ev_lb_fin, 16),
        "lam1_ev_lb_unred_str": mp.nstr(lam1_ev_lb_fin, 16),
        "t_sd_sec": round(t_sd, 2),
        "t_mat_sec": round(t_mat, 2),
        "t_c_sec": round(t_c, 2),
        "t_total_sec": round(time.time() - t0, 2),
        "depends_on_mu_tail": False,
    }


def _save_SD_cache(path, S, D):
    import pickle
    data = {
        "dps": mp.iv.dps,
        "S": [(x._mpi_[0], x._mpi_[1]) for x in S],
        "D": [(x._mpi_[0], x._mpi_[1]) for x in D],
    }
    with open(path, "wb") as f:
        pickle.dump(data, f)


def _load_SD_cache(path):
    import pickle
    with open(path, "rb") as f:
        data = pickle.load(f)
    assert data["dps"] == mp.iv.dps
    S = [mp.iv.mpf([mp.mpf(lo), mp.mpf(hi)]) for lo, hi in data["S"]]
    D = [mp.iv.mpf([mp.mpf(lo), mp.mpf(hi)]) for lo, hi in data["D"]]
    return S, D


def certify_c28_0_lbs(mu_values=("0.5", "1.0", "1.5"), N_mid=1100, Z=1500, Zmom=8000, dps=100, P=350, J_terms=45):
    """
    Precompute (or load cached) S_m (m=0..Zmom) and D_m (m=0..N_mid) for c=28.0,
    then for each assumed mu_tail in mu_values, assemble Qred components for odd and even
    and run iv.c MODE 4 to get LB(lam0_odd) and LB(lam1_even).
    """
    mp.mp.dps = dps
    mp.iv.dps = dps
    sd_cache_path = os.path.join(SCRATCH, f"sd_28_0_dps{dps}_N{N_mid}_Z{Zmom}.pkl")
    t0 = time.time()
    if os.path.exists(sd_cache_path):
        S, D = _load_SD_cache(sd_cache_path)
        t_sd = time.time() - t0
        print(f"[c=28.0] Loaded cached S(0..{Zmom}), D(0..{N_mid}) in {t_sd:.2f}s", flush=True)
    else:
        S, D = precompute_SD_iv("28.0", M_max=Zmom, N_D_max=N_mid, J_terms=J_terms)
        _save_SD_cache(sd_cache_path, S, D)
        t_sd = time.time() - t0
        print(f"[c=28.0] Precomputed S(0..{Zmom}), D(0..{N_mid}) in {t_sd:.2f}s", flush=True)

    out = []
    for mu_str in mu_values:
        rec = {
            "c": "28.0",
            "N_mid": N_mid,
            "Z": Z,
            "Zmom": Zmom,
            "KT": 8,
            "eta": "1e-3",
            "dps": dps,
            "P": P,
            "mu_tail_assumed": mu_str,
            "rigor_status": f"CONDITIONAL on unproven assumption Q|_{{n>{N_mid}}} >= {mu_str}*I",
        }
        # ODD sector: LB(lam0_odd)
        t_o0 = time.time()
        comp_od = assemble_qred_components_iv(
            "28.0", "odd", N_mid=N_mid, Z=Z, Zmom=Zmom, mu_tail=mu_str, KT=8, eta="1e-3", S=S, D=D
        )
        t_o_asm = time.time() - t_o0
        t_o1 = time.time()
        try:
            res_od = run_qred_c_engine(
                comp_od["Q_unred"], comp_od["B_exact"], comp_od["V"], comp_od["M_gram"],
                comp_od["inv_mu"], comp_od["coeff_tay"], comp_od["rem_diag"],
                P=P, v_iv=None, scratch_dir=SCRATCH,
            )
            rec["odd_pd"] = True
            rec["lam0_od_lb_str"] = mp.nstr(mp.mpf(res_od["inv_frob_sq"].a), 16)
        except Exception as e:
            rec["odd_pd"] = False
            rec["odd_err"] = str(e)
            rec["lam0_od_lb_str"] = "NOT_PD"
        rec["odd_asm_sec"] = round(t_o_asm, 2)
        rec["odd_c_sec"] = round(time.time() - t_o1, 2)
        rec["odd_rem_diag_ub"] = comp_od["info"]["rem_diag_ub"]
        rec["odd_cs_trace_ub"] = comp_od["info"]["cs_trace_ub"]

        # EVEN sector: LB(lam1_even) (and LB(lam0_even))
        t_e0 = time.time()
        comp_ev = assemble_qred_components_iv(
            "28.0", "even", N_mid=N_mid, Z=Z, Zmom=Zmom, mu_tail=mu_str, KT=8, eta="1e-3", S=S, D=D
        )
        t_e_asm = time.time() - t_e0
        t_e1 = time.time()
        try:
            res_ev = run_qred_c_engine(
                comp_ev["Q_unred"], comp_ev["B_exact"], comp_ev["V"], comp_ev["M_gram"],
                comp_ev["inv_mu"], comp_ev["coeff_tay"], comp_ev["rem_diag"],
                P=P, v_iv="auto", scratch_dir=SCRATCH,
            )
            rec["even_pd"] = True
            rec["lam0_ev_lb_str"] = mp.nstr(mp.mpf(res_ev["inv_frob_sq"].a), 16)
            rec["lam1_ev_lb_str"] = mp.nstr(mp.mpf(res_ev["inv_proj_frob_sq"].a), 16)
        except Exception as e:
            rec["even_pd"] = False
            rec["even_err"] = str(e)
            rec["lam0_ev_lb_str"] = "NOT_PD"
            rec["lam1_ev_lb_str"] = "NOT_PD"
        rec["even_asm_sec"] = round(t_e_asm, 2)
        rec["even_c_sec"] = round(time.time() - t_e1, 2)
        rec["even_rem_diag_ub"] = comp_ev["info"]["rem_diag_ub"]
        rec["even_cs_trace_ub"] = comp_ev["info"]["cs_trace_ub"]

        print(
            f"[c=28.0 mu_tail(ASSUMED)={mu_str}] odd_pd={rec['odd_pd']} lam0_od_lb={rec['lam0_od_lb_str']} | "
            f"even_pd={rec['even_pd']} lam1_ev_lb={rec['lam1_ev_lb_str']} | "
            f"times=(od:{rec['odd_asm_sec']}+{rec['odd_c_sec']}s, ev:{rec['even_asm_sec']}+{rec['even_c_sec']}s)",
            flush=True,
        )
        out.append(rec)

    return {"t_sd_sec": round(t_sd, 2), "records": out}


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    out_path = os.path.join(SCRATCH, "fork_25_21_to_28_0_results.json")
    results = {}
    if os.path.exists(out_path):
        with open(out_path, "r") as f:
            results = json.load(f)

    if mode in ("c25", "all"):
        r25 = certify_c25_21_ub(N_ev=1100, dps=100, P=350)
        results["c25_21"] = r25
        with open(out_path, "w") as f:
            json.dump(results, f, indent=2)
        print("c=25.21 result:", json.dumps(r25, indent=2), flush=True)

    if mode == "c28_sd":
        mp.mp.dps = 100
        mp.iv.dps = 100
        sd_cache_path = os.path.join(SCRATCH, "sd_28_0_dps100_N1100_Z8000.pkl")
        t0 = time.time()
        S, D = precompute_SD_iv("28.0", M_max=8000, N_D_max=1100, J_terms=45)
        _save_SD_cache(sd_cache_path, S, D)
        print(f"Precomputed & cached S, D for c=28.0 in {time.time()-t0:.2f}s", flush=True)

    if mode in ("c28", "all"):
        mu_vals = tuple(sys.argv[2:]) if len(sys.argv) > 2 else ("0.5", "1.0", "1.5")
        r28_new = certify_c28_0_lbs(mu_values=mu_vals, N_mid=1100, Z=1500, Zmom=8000, dps=100, P=350)
        existing = {r["mu_tail_assumed"]: r for r in results.get("c28_0", {}).get("records", [])}
        for r in r28_new["records"]:
            existing[r["mu_tail_assumed"]] = r
        ordered = [existing[k] for k in sorted(existing.keys(), key=float)]
        results["c28_0"] = {"t_sd_sec": r28_new["t_sd_sec"], "records": ordered}
        with open(out_path, "w") as f:
            json.dump(results, f, indent=2)

    if "c25_21" in results and "c28_0" in results:
        mp.mp.dps = 100
        ub1 = mp.mpf(results["c25_21"]["lam0_ev_ub_str"])
        print("\n=== CONDITIONAL FORK SUMMARY [25.21 -> 28.0] (ASSUMING mu_tail) ===")
        for rec in results["c28_0"]["records"]:
            ok = False
            if rec["odd_pd"] and rec["even_pd"]:
                lb2_od = mp.mpf(rec["lam0_od_lb_str"])
                lb2_l1 = mp.mpf(rec["lam1_ev_lb_str"])
                ok = (ub1 < lb2_od) and (ub1 < lb2_l1) and (lb2_od > 0) and (lb2_l1 > 0)
            rec["fork_holds_conditional"] = ok
            print(
                f"mu_tail(ASSUMED)={rec['mu_tail_assumed']:>4}: "
                f"fork_holds_CONDITIONAL={ok} | "
                f"UB_lam0_ev(25.21)={results['c25_21']['lam0_ev_ub_str']} vs "
                f"LB_lam0_od(28.0)={rec['lam0_od_lb_str']}, LB_lam1_ev(28.0)={rec['lam1_ev_lb_str']}"
            )
        with open(out_path, "w") as f:
            json.dump(results, f, indent=2)
