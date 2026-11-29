import time, sys
from flint import ctx, arb
import mpmath as mp
import weil_chi4 as W
ctx.prec = 400; mp.mp.prec = 400
c = int(sys.argv[1])
for N in [int(x) for x in sys.argv[2:]]:
    a, B = W.build_Q(c, N)
    Ee, Ve = W.eig_parity(B[0]); Eo, Vo = W.eig_parity(B[1])
    be = W.boundary_vals(Ve, a, 0, N); bo = W.boundary_vals(Vo, a, 1, N)
    m0 = [v[0] for v in Ve]  # <v_n, e_0>
    print(f"N={N}: lam0e={mp.nstr(Ee[0],6)} lam0o={mp.nstr(Eo[0],6)} lam1e={mp.nstr(Ee[1],6)} | v0(a)={mp.nstr(be[0],5)} v1(a)={mp.nstr(be[1],5)} u0(a)={mp.nstr(bo[0],5)} | <v0,e0>={mp.nstr(m0[0],6)} <v1,e0>={mp.nstr(m0[1],5)} | (v1/v0)^2={mp.nstr((be[1]/be[0])**2,5)} lam1/lam0={mp.nstr(Ee[1]/Ee[0],5)}", flush=True)
