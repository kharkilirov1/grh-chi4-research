"""Is the |R_n|-tail of the secular sum stable under refinement?  theta_signed vs theta_abs."""
import sys
from flint import ctx
import mpmath as mp
import weil_chi4 as W
ctx.prec = 400; mp.mp.prec = 400
c = int(sys.argv[1])
for N in [int(x) for x in sys.argv[2:]]:
    a, B = W.build_Q(c, N)
    Ee, Ve = W.eig_parity(B[0]); Eo, Vo = W.eig_parity(B[1])
    be = W.boundary_vals(Ve, a, 0, N); mu = Eo[0]
    R = [Ve[n][0] * be[n] for n in range(len(Ee))]
    t1 = R[1] / (Ee[1] - mu)
    ts = mp.fsum(R[n] / (Ee[n] - mu) for n in range(2, len(Ee))) / t1
    ta = mp.fsum(abs(R[n]) / (Ee[n] - mu) for n in range(2, len(Ee))) / t1
    neg = sum(1 for r in R if r < 0)
    print(f"c={c} N={N}: R0>0:{R[0]>0} R1>0:{R[1]>0}  theta_signed={mp.nstr(ts,4)}  theta_abs={mp.nstr(ta,4)}  #neg R_n={neg}/{len(R)}  min R_n/R_1={mp.nstr(min(R)/R[1],3)}", flush=True)
