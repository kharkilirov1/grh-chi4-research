import sys, json
from flint import ctx, arb
import mpmath as mp
import weil_chi4 as W
ctx.prec = 400; mp.mp.prec = 400
c, Nm = int(sys.argv[1]), int(sys.argv[2])
D = json.load(open(f'chain_c{c}_N{Nm}.json'))
a, B = W.build_Q(c, Nm)
Qo = W.to_mp(B[1]); aa = W.a2m(a)
no = Qo.rows
h = mp.matrix([mp.mpf(x) for x in D['h']])           # J* g_*  (odd coefficients, degrees 1..Nm)
nu = mp.mpf(D['nu'])
t = mp.matrix([aa * mp.sqrt(2 * aa / 3) if i == 0 else 0 for i in range(no)])   # t = a*sqrt(2a/3)*phi_1
r = mp.lu_solve(Qo - nu * mp.eye(no), t)
cos = (r.T * h)[0] / mp.sqrt((r.T * r)[0] * (h.T * h)[0])
print(f"c={c}: mirror identity  J*g_* || (Q^o - nu0)^-1 t :  |cos angle| = {mp.nstr(abs(cos),12)}   (1 - |cos| = {mp.nstr(1-abs(cos),3)})")
# kappa_* from resolvent vector: ||r||^2 / ||r'||^2 with r' = derivative (even), via J*: r = J* g  =>  g = -r'
