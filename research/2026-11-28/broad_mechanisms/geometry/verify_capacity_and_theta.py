#!/usr/bin/env python3
"""Exact finite models for the 2026-11-28 GRH mechanism audit.

This verifies algebraic identities, not GRH and not an Alpoge transfer map.
Run from any directory; the JSON report is written beside this file.
"""
import json
from fractions import Fraction
from pathlib import Path
import sympy as s


def cp(kraus, x):
    return sum((a*x*a.T for a in kraus), s.zeros(x.rows))


A = [
    s.Matrix([[0, 0, 0], [0, 0, -1], [0, 1, 0]]),
    s.Matrix([[0, 0, 1], [0, 0, 0], [-1, 0, 0]]),
    s.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 0]]),
]
D = [
    s.Matrix([[0, 1], [1, 0]]),
    s.Matrix([[1, 0], [0, -1]]),
    s.Matrix([[0, 1], [-1, 0]]),
]
x, y, z = s.symbols("x y z")
pencil = x*A[0]+y*A[1]+z*A[2]
assert pencil.det() == 0
M = sum((s.kronecker_product(a, d) for a, d in zip(A, D)), s.zeros(6))
assert M.det() == 4
assert M.rank() == 6
kappa_matrix = sum((d.T*d for d in D), s.zeros(2))
assert kappa_matrix == 3*s.eye(2)

X = s.Matrix(3, 3, s.symbols("x0:9"))
assert cp(A, X) == s.trace(X)*s.eye(3)-X.T
assert cp(A, s.eye(3)) == 2*s.eye(3)

# Exact eigenvalue formula.  Each (a+b)>=2sqrt(ab), so the ratio is >=8;
# equality holds at a=b=c=1.  The factorization below is an extra exact check.
a, b, c = s.symbols("a b c", positive=True)
ratio = (a+b)*(a+c)*(b+c)/(a*b*c)
assert s.expand((a+b)*(a+c)*(b+c)-8*a*b*c) == s.expand(
    a*(b-c)**2+b*(c-a)**2+c*(a-b)**2
)
assert ratio.subs({a: 1, b: 1, c: 1}) == 8
witness_bound = abs(M.det())**s.Rational(2, 2)/s.Integer(3)**3
assert witness_bound == s.Rational(4, 27)
trace_at_identity = s.trace(cp(A, s.eye(3)))
lambda_min_from_witness = witness_bound/(trace_at_identity/s.Integer(2))**2
lambda_min_from_exact_capacity = s.Integer(8)/(trace_at_identity/s.Integer(2))**2
assert lambda_min_from_witness == s.Rational(4, 243)
assert lambda_min_from_exact_capacity == s.Rational(8, 9)

# A matched one-point-moment model with the same three ranks, norms and T(I),
# but common kernel.  Weak filling of the entire target still holds.
B = [
    s.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 0]]),
    s.Matrix([[0, 0, 0], [1, 0, 0], [0, 1, 0]]),
    s.Matrix([[0, 1, 0], [0, 0, 0], [1, 0, 0]]),
]
assert cp(B, s.eye(3)) == cp(A, s.eye(3))
assert [v.rank() for v in A] == [v.rank() for v in B] == [2, 2, 2]
assert [s.trace(v.T*v) for v in A] == [s.trace(v.T*v) for v in B] == [2, 2, 2]
assert s.Matrix.hstack(*A).rank() == s.Matrix.hstack(*B).rank() == 3
e3 = s.Matrix([0, 0, 1])
assert all(v*e3 == s.zeros(3, 1) for v in B)
t = s.symbols("t", positive=True)
Y = s.diag(t, t, t**-2)
assert Y.det() == 1
assert cp(B, Y) == 2*t*s.eye(3)
assert cp(B, Y).det() == 8*t**3


def chi4(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def rho(n):
    return sum(chi4(d) for d in s.divisors(n))


def lam(n):
    if n <= 1:
        return s.Integer(0)
    factors = s.factorint(n)
    if len(factors) != 1:
        return s.Integer(0)
    p = next(iter(factors))
    return s.log(p)*(1-chi4(n))


def arith_height_coeff(n):
    return s.expand(sum(lam(d)*rho(n//d) for d in s.divisors(n)))


for n in range(1, 65):
    equivalent = sum(chi4(d)*s.log(s.Rational(n, d*d)) for d in s.divisors(n))
    assert s.simplify(s.expand_log(equivalent-arith_height_coeff(n), force=True).expand()) == 0

p = 3
H = s.Matrix([[arith_height_coeff(i*j) for j in (1, p)] for i in (1, p)])
assert H == s.Matrix([[0, 2*s.log(3)], [2*s.log(3), 0]])
assert H.det() == -4*s.log(3)**2
N = 16
R = s.Matrix(N, N, lambda i, j: rho((i+1)//(j+1)) if (i+1) % (j+1) == 0 else 0)
diag_lam = s.diag(*(lam(n) for n in range(1, N+1)))
G = R*diag_lam*R.T
assert R.det() == 1
assert R.inv()*G*R.inv().T == diag_lam

# Distribution identity, including jumps with midpoint values.
def square_wave(u):
    u = Fraction(u)
    r = u-4*(u//4)
    if r in (1, 3):
        return Fraction(1, 2)
    return Fraction(int(1 < r < 3))


distribution_cases = 0
for odd_m in range(1, 16, 2):
    for denominator in range(1, 10):
        for numerator in range(-80, 81):
            u0 = Fraction(numerator, denominator)
            lhs = sum(square_wave((u0+4*j)/odd_m) for j in range(odd_m))
            rhs = Fraction(odd_m-chi4(odd_m), 2)+chi4(odd_m)*square_wave(u0)
            assert lhs == rhs
            distribution_cases += 1
for j in range(1, 64):
    xx = Fraction(j, 64)
    assert square_wave(1/xx)+square_wave(1/xx+2) == 1

# A common triangular flag makes the blowup determinant an ordinary product.
J = s.Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
C1, C2 = s.eye(3)+J, 2*s.eye(3)+J**2
assert C1*C2 == C2*C1
commuting_blowup = s.kronecker_product(C1, D[0])+s.kronecker_product(C2, D[1])
assert commuting_blowup.det() == (D[0]+2*D[1]).det()**3 == -125

# Compression alone can manufacture noncommutativity.
P = s.eye(3)-s.ones(3)/3
Q = s.eye(3)-P
E1, E2 = s.diag(1, 0, 0), s.diag(0, 1, 0)
compressed_commutator = (P*E1*P)*(P*E2*P)-(P*E2*P)*(P*E1*P)
assert compressed_commutator == P*E2*Q*E1*P-P*E1*Q*E2*P
assert s.trace(compressed_commutator.T*compressed_commutator) == s.Rational(2, 27)

# Restriction of scalars of the real quadratic unit sqrt(2)-1.
unit_res = s.Matrix([[-1, 2], [1, -1]])
assert unit_res.det() == -1
unit_cap_1 = (s.sqrt(2)-1)**2
unit_cap_2 = (s.sqrt(2)+1)**2
assert s.simplify(unit_cap_1*unit_cap_2) == 1

# Local clearing of one fixed rational column lattice glues by a lattice basis.
clearer = s.diag(2, 3)
lattice_basis = clearer.inv()
swap = s.Matrix([[0, 1], [1, 0]])
local_clearer_2 = s.diag(2, 1)
local_clearer_3 = s.diag(1, 3)
clear_A = [lattice_basis, lattice_basis*swap]
assert [clearer*a0 for a0 in clear_A] == [s.eye(2), swap]
assert local_clearer_2*lattice_basis == s.diag(1, s.Rational(1, 3))
assert local_clearer_3*lattice_basis == s.diag(s.Rational(1, 2), 1)
aa, cc, uu, vv = s.symbols("aa cc uu vv", real=True)
hermitian_Y = s.Matrix([[aa, uu+s.I*vv], [uu-s.I*vv, cc]])
integer_image = hermitian_Y+swap*hermitian_Y*swap
assert s.expand(integer_image.det()-4*hermitian_Y.det()-(aa-cc)**2-4*vv**2) == 0
glued_exact_capacity = s.Integer(4)/clearer.det()**2
glued_capacity_bound = 1/clearer.det()**2
assert glued_exact_capacity == s.Rational(1, 9)
assert glued_capacity_bound == s.Rational(1, 36)
anisotropic_clearer = s.diag(8, s.Rational(1, 8))
anisotropic_A = [anisotropic_clearer.inv(), anisotropic_clearer.inv()*swap]
assert anisotropic_clearer.det() == 1
anisotropic_P = cp(anisotropic_A, s.eye(2))
assert anisotropic_P == s.diag(s.Rational(1, 32), 128)
assert anisotropic_P.det() == 4

report = {
    "status": "all exact identities verified; no GRH claim",
    "skew_model": {
        "scalar_pencil_determinant": str(pencil.det()),
        "tensor_witness_determinant": str(M.det()),
        "tensor_witness_rank": M.rank(),
        "kappa": 3,
        "elementary_capacity_lower_bound": str(witness_bound),
        "exact_capacity": 8,
        "trace_T_at_identity": str(trace_at_identity),
        "lambda_min_from_witness": str(lambda_min_from_witness),
        "lambda_min_from_exact_capacity": str(lambda_min_from_exact_capacity),
        "exact_lambda_min_T_at_identity": 2,
        "kraus_ranks": [v.rank() for v in A],
        "sum_image_rank": s.Matrix.hstack(*A).rank(),
        "tensor_witness": M.tolist(),
    },
    "same_moment_common_kernel_model": {
        "T_at_identity": (2*s.eye(3)).tolist(),
        "kraus_ranks": [v.rank() for v in B],
        "sum_image_rank": s.Matrix.hstack(*B).rank(),
        "capacity": 0,
        "degenerating_determinant": str(cp(B, Y).det()),
    },
    "arithmetic_theta_model": {
        "indefinite_pairing_at_1_3": [[str(v) for v in H.row(i)] for i in range(2)],
        "pairing_determinant": str(H.det()),
        "positive_repair_congruence_checked_to": N,
        "coefficient_identity_checked_to": 64,
    },
    "commuting_and_phase_models": {
        "distribution_cases_including_jumps": distribution_cases,
        "mobius_complement_cases": 63,
        "commuting_blowup_determinant": str(commuting_blowup.det()),
        "compression_commutator_Frobenius_squared": "2/27",
    },
    "number_field_capacity_model": {
        "field": "Q(sqrt(2))",
        "integer_restriction_determinant": str(unit_res.det()),
        "capacities": [str(unit_cap_1), str(unit_cap_2)],
        "capacity_product": "1",
    },
    "local_clearing_gluing_model": {
        "global_clearer": clearer.tolist(),
        "local_budget": "log(2)+log(3)=log(6)",
        "capacity_lower_bound": str(glued_capacity_bound),
        "exact_capacity": str(glued_exact_capacity),
        "anisotropy_clearer_det": "1",
        "anisotropy_clearer_norm": "8",
        "anisotropy_capacity": "4",
        "anisotropy_frame_eigenvalues": ["1/32", "128"],
    },
}
out = Path(__file__).with_name("exact_model_results.json")
out.write_text(json.dumps(report, ensure_ascii=False, indent=2, default=str)+"\n")
print(json.dumps(report, ensure_ascii=False, indent=2, default=str))
