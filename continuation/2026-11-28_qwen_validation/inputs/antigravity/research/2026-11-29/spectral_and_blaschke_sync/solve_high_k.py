#!/usr/bin/env python3
"""Zero-copy blocked Cholesky solver in pure NumPy (OpenBLAS DGEMM) for k = 0 .. 13 (N = 24,576).

Scope: diagnostic finite-scale computation on V_{N_k} (N_k = 3 * 2^k).
Does NOT prove GRH(chi_4).

Usage:
  1. Build and run fast_lz_simd:
     gcc -O3 -march=native -fopenmp fast_lz_simd.c -o fast_lz_simd.exe -lm
     ./fast_lz_simd.exe 13 lz_k13.bin
  2. Solve all Cholesky projections k = 0 .. 13:
     python solve_high_k.py lz_k13.bin high_k13_results.json
"""
from __future__ import annotations

import json
import math
import struct
import sys
import time
from pathlib import Path
import numpy as np


def inplace_blocked_cholesky_and_solve(M: np.ndarray, rhs: np.ndarray, B: int = 2048):
    """In-place lower-triangular blocked Cholesky + forward substitution using OpenBLAS DGEMM."""
    N = M.shape[0]
    y = rhs.copy()
    for i in range(0, N, B):
        j = min(i + B, N)
        L_ii = np.linalg.cholesky(M[i:j, i:j])
        M[i:j, i:j] = L_ii
        y[i:j] = np.linalg.solve(L_ii, y[i:j])
        if j < N:
            L_ii_inv_T = np.linalg.inv(L_ii).T
            M[j:N, i:j] = M[j:N, i:j] @ L_ii_inv_T
            X = M[j:N, i:j]
            y[j:N] -= X @ y[i:j]
            RCHUNK = 4096
            for r0 in range(j, N, RCHUNK):
                r1 = min(r0 + RCHUNK, N)
                M[r0:r1, j:r1] -= X[r0 - j:r1 - j] @ X[:r1 - j].T
    diag = np.diag(M).copy()
    return diag, y


def main() -> int:
    if len(sys.argv) < 3:
        print("Usage: python solve_high_k.py <lz_k13.bin> <high_k13_results.json>", file=sys.stderr)
        return 2

    bin_path = Path(sys.argv[1])
    json_out = Path(sys.argv[2])

    with bin_path.open("rb") as fp:
        max_k, max_N = struct.unpack("<iI", fp.read(8))
        tri_len = max_N * (max_N - 1) // 2

    psi_tri = np.memmap(bin_path, dtype=np.float64, mode="r", offset=8, shape=(tri_len,))
    vh_offset = 8 + tri_len * 8
    vH_list = []
    with bin_path.open("rb") as fp:
        fp.seek(vh_offset)
        for k in range(max_k + 1):
            N = 3 << k
            vH_list.append(np.frombuffer(fp.read(N * 8), dtype=np.float64).copy())

    normH12_sq = math.pi / (2.0 * math.sqrt(3.0))
    inner_1_H12 = math.log(2.0 + math.sqrt(3.0)) / math.sqrt(3.0)

    levels = []
    for k in range(max_k + 1):
        t0 = time.time()
        N = 3 << k
        M = np.empty((N, N), dtype=np.float64)
        cols = np.arange(1, N + 1, dtype=np.int64)
        CHUNK = 512
        for r0 in range(0, N, CHUNK):
            r1 = min(N, r0 + CHUNK)
            rows = np.arange(r0 + 1, r1 + 1, dtype=np.int64)[:, None]
            G = np.gcd(rows, cols[None, :])
            P = np.maximum(rows, cols[None, :]) // G
            Q = np.minimum(rows, cols[None, :]) // G
            mask_eq = P == Q
            t_idx = ((P - 1) * (P - 2)) // 2 + (Q - 1)
            t_idx[mask_eq] = 0
            vals = psi_tri[t_idx]
            vals[mask_eq] = math.pi / 4.0
            M[r0:r1, :] = (G / float(N)) * vals

        t_fill = time.time() - t0
        v1 = (math.pi / 4.0) * (cols.astype(np.float64) / float(N))
        vH = vH_list[k]
        rhs = np.column_stack([v1, vH])

        diag, sol = inplace_blocked_cholesky_and_solve(M, rhs, B=2048)
        min_jge2_scaled = float(np.min((diag[1:] ** 2) * N))

        y1 = sol[:, 0]
        yH = sol[:, 1]
        delta_k = 1.0 - float(np.dot(y1, y1))
        eps_k = normH12_sq - float(np.dot(yH, yH))
        eta_k = inner_1_H12 - float(np.dot(y1, yH))
        cos2_k = (eta_k * eta_k) / (delta_k * eps_k)
        lnN = math.log(N)
        dt = time.time() - t0

        levels.append({
            "k": k, "N": N, "lnN": lnN,
            "delta": delta_k, "eps": eps_k, "eta": eta_k,
            "lnN_delta": lnN * delta_k,
            "lnN_eps": lnN * eps_k,
            "lnN_eta": lnN * eta_k,
            "cos2_q_r": cos2_k,
            "min_N_Ljj_sq_jge2": min_jge2_scaled,
            "seconds": round(dt, 2),
        })
        print(
            f"k={k:2d} N={N:5d} ({dt:6.2f}s, fill={t_fill:5.2f}s): "
            f"delta={delta_k:.12f} lnN*d={lnN*delta_k:.6f} lnN*e={lnN*eps_k:.6f} "
            f"lnN*et={lnN*eta_k:.6f} cos2={cos2_k:.6f}",
            flush=True,
        )
        del M

    steps = []
    sum_g = 0.0
    for k in range(max_k):
        cur, nxt = levels[k], levels[k + 1]
        dh_sq = cur["eps"] - nxt["eps"]
        dqh = cur["eta"] - nxt["eta"]
        gk = (dqh * dqh) / dh_sq
        gam = gk / cur["delta"]
        sum_g += gam
        tot_drop = (cur["delta"] - nxt["delta"]) / cur["delta"]
        share = gk / (cur["delta"] - nxt["delta"])
        steps.append({
            "k": k,
            "N_step": f"{cur['N']}->{nxt['N']}",
            "gamma_k": gam,
            "k_plus_1_gamma_k": (k + 1) * gam,
            "lnN_gamma_k": cur["lnN"] * gam,
            "partial_sum_gamma": sum_g,
            "tot_rel_drop": tot_drop,
            "share_of_step": share,
            "cos2_q_r": cur["cos2_q_r"],
        })

    out = {
        "date": "2026-11-29",
        "numerical_status": "diagnostic",
        "grh_proved": False,
        "max_k": max_k,
        "max_N": max_N,
        "levels": levels,
        "steps": steps,
    }
    json_out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print("Saved JSON results to", json_out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
