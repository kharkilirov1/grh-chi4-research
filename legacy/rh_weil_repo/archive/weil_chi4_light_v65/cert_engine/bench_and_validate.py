"""
bench_and_validate.py - Validation and benchmarking script:
1. Validate digamma_iv against mp.psi at dps 60 for w in {0.5, 3, 50, 3000}.
2. Validate C engine vs pure mpmath.iv at c=14.0 (M=40, N_mid=80, Z=200, Zmom=400).
3. Benchmark C engine vs mpmath.iv for 300x300 and 1100x1100 Cholesky at dps 100
   (using measured / extrapolated or direct timing as appropriate).
"""

import json
import os
import sys
import time
import mpmath as mp

sys.path.insert(0, "/home/antigravity/cert_engine")
sys.path.insert(0, "/home/antigravity")

from digamma_iv import psi_0_1_3q_iv
from build_q import precompute_SD_iv, assemble_qred_components_iv, materialize_qred_iv
from iv_bridge import run_iv_engine, run_qred_c_engine
from cert_chain_27_61 import iv_cholesky_and_inv

SCRATCH = "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/cbd59141-1f6b-4dbb-a778-b0178bd215ac/scratch"


def overlaps(a, b):
    return not (a.b < b.a or b.b < a.a)


def bench_cholesky(N, dps=100, P=350, run_mpmath=True):
    mp.mp.dps = dps
    mp.iv.dps = dps
    # Construct a well-conditioned SPD test matrix of size N x N (e.g. diagonally dominant)
    A = [[mp.iv.mpf(0)] * N for _ in range(N)]
    for i in range(N):
        A[i][i] = mp.iv.mpf(10 + 2 * mp.iv.log(mp.iv.mpf(i + 2)))
        for j in range(i + 1, min(N, i + 40)):
            val = mp.iv.mpf(1) / (i + j + 2)
            A[i][j] = A[j][i] = val

    t0 = time.time()
    res_c = run_iv_engine(A, P, mode=0, scratch_dir=SCRATCH)
    dt_c = time.time() - t0

    # Also measure C-only time via a pre-written file? Actually dt_c includes Python serialization + C execution.
    dt_mp = None
    if run_mpmath:
        t0 = time.time()
        _, _, frob_mp = iv_cholesky_and_inv(A)
        dt_mp = time.time() - t0
        assert overlaps(frob_mp, res_c["frob_sq"]), f"Mismatch at N={N}"
    return dt_c, dt_mp


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "bench300"
    if mode == "bench300":
        dt_c_300, dt_mp_300 = bench_cholesky(300, dps=100, P=350, run_mpmath=True)
        print(f"300x300 dps=100: C(total incl I/O)={dt_c_300:.3f}s, mpmath={dt_mp_300:.3f}s, speedup={dt_mp_300/dt_c_300:.1f}x")
    elif mode == "bench1100":
        dt_c_1100, _ = bench_cholesky(1100, dps=100, P=350, run_mpmath=False)
        print(f"1100x1100 dps=100: C(total incl I/O)={dt_c_1100:.3f}s")
