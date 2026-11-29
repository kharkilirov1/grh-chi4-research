"""Boundary (Hadamard-type) representation test:  d lambda_n / da  versus  v_n(a)^2  at fixed basis size.
If  d lambda_n/da = -kappa_b * A_n^2  with a universal kappa_b and v_n(a)_N = s_N * A_n (common resolution factor),
then  beta_n = |d lambda_n/da| / v_n(a)_N^2  is n-independent (and parity-independent)."""
import sys
from flint import ctx
import mpmath as mp
import weil_chi4 as W
ctx.prec = 400; mp.mp.prec = 400
c = int(sys.argv[1]); N = int(sys.argv[2]); dl = mp.mpf(sys.argv[3]) if len(sys.argv) > 3 else mp.mpf('1e-4')
a0 = mp.log(c) / 2
res = {}
for tag, aa in (('m', a0 - dl), ('0', a0), ('p', a0 + dl)):
    s = mp.nstr(aa, 110)
    from flint import arb
    a, B = W.build_Q(None, N, a=arb(s))
    Ee, Ve = W.eig_parity(B[0]); Eo, Vo = W.eig_parity(B[1])
    res[tag] = (a, Ee, Ve, Eo, Vo)
a, Ee, Ve, Eo, Vo = res['0']
be = W.boundary_vals(Ve, a, 0, N); bo = W.boundary_vals(Vo, a, 1, N)
T = mp.pi * c / 2
print(f"c={c} N={N} delta={mp.nstr(dl,3)}   4T_c={mp.nstr(4*T,6)}")
rows = []
for par, E0, bv, name in ((0, Ee, be, 'even'), (1, Eo, bo, 'odd')):
    for n in range(3):
        Em = res['m'][1 + 2 * par][n]; Ep = res['p'][1 + 2 * par][n]
        d = (Ep - Em) / (2 * dl)
        L = -d / E0[n]
        beta = abs(d) / bv[n] ** 2
        rows.append((name, n, E0[n], L, beta))
b0 = rows[0][4]
for name, n, lam, L, beta in rows:
    print(f"  {name} n={n}: lam={mp.nstr(lam,7)}  -dlog(lam)/da={mp.nstr(L,7)} (/4T={mp.nstr(L/(4*T),5)})  beta_n/beta_0e={mp.nstr(beta/b0,6)}")
