"""Astra round-11 model: K=Q(sqrt-7), a=18. Branches L_j^-, L_j^+ (eq.3).
Computes: contents, Mahler measures, pairwise resultants, Res(F-prim,F+),
p-adic valuations at 5,13,17, reduced resultant (HNF), covolumes, Fischer loss."""
import sys, math
from flint import fmpz, fmpz_poly, fmpz_mat, arb, acb, ctx
ctx.prec = 400

a = int(sys.argv[1]) if len(sys.argv) > 1 else 18

def mul(x, y):  # (x0 + x1 w)(y0 + y1 w), w^2 = w - 2
    p0 = x[0]*y[0] - 2*x[1]*y[1]
    p1 = x[0]*y[1] + x[1]*y[0] + x[1]*y[1]
    return (p0, p1)

def power(g, e):
    r = (1, 0)
    for _ in range(e):
        r = mul(r, g)
    return r

g1 = (-4, 3)   # 3w-4
g2 = (5, -1)   # 5-w
for g in (g1, g2):
    assert g[0]**2 + g[0]*g[1] + 2*g[1]**2 == 22

Lm, Lp, cm = [], [], []
for j in range(1, a+1):
    H = 22**j
    A1, B1 = power(g1, 2*j); A2, B2 = power(g2, 2*j)
    V1, U1 = 2*A1 + B1, B1
    V2, U2 = 2*A2 + B2, B2
    assert V1*V1 + 7*U1*U1 == 4*H*H and V2*V2 + 7*U2*U2 == 4*H*H
    lm = fmpz_poly([U1*H, U1*V1, U2*H, U2*V2])
    lp = fmpz_poly([H*V1, V1*V1 - 2*H*H, H*V2, V2*V2 - 2*H*H])
    c = math.gcd(U1, U2)
    assert lp.content() == 1 and lm.content() == abs(c)
    Lm.append(lm); Lp.append(lp); cm.append(abs(c))

def vp(n, p):
    n = abs(int(n)); k = 0
    while n and n % p == 0:
        n //= p; k += 1
    return k

def logM(f):
    rts = f.complex_roots()
    s = math.log(abs(int(f[f.degree()])))
    for r, mult in rts:
        ab = float(abs(r).mid())
        if ab > 1: s += mult*math.log(ab)
    return s

P = (5, 13, 17)
logG = sum(math.log(c) for c in cm)
print("a =", a)
print("log cont F- =", round(logG, 6), " v_p(cont) =", [sum(vp(c, p) for c in cm) for p in P])
Am = sum(logM(f) for f in Lm)/a
Ap = sum(logM(f) for f in Lp)/a
print("A_a^- =", round(Am, 6), " A_a^+ =", round(Ap, 6))
logMprim = a*Am - logG
print("log M(F-prim) =", round(logMprim, 6), " log M(F+) =", round(a*Ap, 6))

Lmp = [f // fmpz(c) for f, c in zip(Lm, cm)]
# pairwise resultants
logR = 0.0; vR = [0, 0, 0]; diag = [0, 0, 0]
for j, f in enumerate(Lmp):
    for k, g in enumerate(Lp):
        r = f.resultant(g) if hasattr(f, 'resultant') else None
        r = int(r)
        assert r != 0
        logR += math.log(abs(r))
        for i, p in enumerate(P):
            v = vp(r, p); vR[i] += v
            if j == k: diag[i] += v
print("log|Res(F-prim,F+)| =", round(logR, 6))
print("main term 3a*(logM- + logM+) =", round(3*a*(logMprim + a*Ap), 6))
print("v_p(Res) p=5,13,17:", vR, " diagonal j=k part:", diag)
print("sum v_p log p =", round(sum(v*math.log(p) for v, p in zip(vR, P)), 6))

Fm = fmpz_poly([1]); Fp = fmpz_poly([1])
for f in Lmp: Fm *= f
for g in Lp: Fp *= g
d = Fm.degree(); assert d == 3*a and Fp.degree() == 3*a
# Sylvester matrix: rows Z^i Fm (i<d), Z^i Fp (i<d); columns = coeff degree 2d-1..0
N = 2*d
def row(f, i):
    v = [0]*N
    for e in range(f.degree()+1):
        v[N-1-(e+i)] = int(f[e])
    return v
rows = [row(Fm, i) for i in range(d)] + [row(Fp, i) for i in range(d)]
S = fmpz_mat(rows)
detS = S.det()
print("check |det Syl| = |Res|:", abs(math.log(abs(int(detS))) - logR) < 1e-6)
Hn = S.hnf()
red = int(Hn[N-1, N-1])
print("reduced resultant: log =", round(math.log(abs(red)), 6),
      " v_p =", [vp(red, p) for p in P])
# other prime factors of red: trial small primes
rest = abs(red)
for p in P:
    while rest % p == 0: rest //= p
print("log of reduced resultant outside 5,13,17 =", round(math.log(rest) if rest > 1 else 0.0, 6))

def logcovol(f, r):
    M = fmpz_mat([row_r(f, i, r) for i in range(r)])
    G = M * M.transpose()
    return 0.5*math.log(int(G.det()))
def row_r(f, i, r):
    n = f.degree() + r
    v = [0]*n
    for e in range(f.degree()+1): v[e+i] = int(f[e])
    return v
cvm = logcovol(Fm, d); cvp = logcovol(Fp, d)
print("r=d: log covol(F-prim P_<d) =", round(cvm, 6), " vs d*logM =", round(d*logMprim, 6))
print("r=d: log covol(F+ P_<d)     =", round(cvp, 6), " vs d*logM =", round(d*a*Ap, 6))
print("Fischer loss = covol- + covol+ - log|Res| =", round(cvm + cvp - logR, 6))
print("lower bound for log covol-: log|Res| - log covol+ =", round(logR - cvp, 6))
