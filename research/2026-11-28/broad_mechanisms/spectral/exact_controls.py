"""Exact root-multiset controls for the Hardy scattering quotient.

No numerical eigenvalues are used. Heights are elements of Q(sqrt(2)).
"""
from __future__ import annotations

from collections import Counter, deque
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import total_ordering
import json
from pathlib import Path


@total_ordering
@dataclass(frozen=True)
class K:
    a: Q = Q(0)
    b: Q = Q(0)

    def __add__(self, other: K) -> K:
        return K(self.a + other.a, self.b + other.b)

    def __neg__(self) -> K:
        return K(-self.a, -self.b)

    def __sub__(self, other: K) -> K:
        return self + (-other)

    def scale(self, scalar: int) -> K:
        return K(scalar * self.a, scalar * self.b)

    def sign(self) -> int:
        if self.b == 0:
            return (self.a > 0) - (self.a < 0)
        if self.a == 0:
            return (self.b > 0) - (self.b < 0)
        if self.a > 0 and self.b > 0:
            return 1
        if self.a < 0 and self.b < 0:
            return -1
        sqdiff = self.a * self.a - 2 * self.b * self.b
        assert sqdiff != 0, "sqrt(2) is irrational"
        return (1 if sqdiff > 0 else -1) * (1 if self.a > 0 else -1)

    def __lt__(self, other: K) -> bool:
        return (self - other).sign() < 0

    def __abs__(self) -> K:
        return self if self.sign() >= 0 else -self

    def render(self) -> str:
        return f"({self.a}) + ({self.b})*sqrt(2)"


ZERO = K()
delta = K(Q(2, 5))
omegas = [K(Q(1, 10)), K(Q(0), Q(1, 10))]
seen = {delta}
todo = deque([delta])
edges = []
while todo:
    r = todo.popleft()
    for j, omega in enumerate(omegas):
        if r > omega:
            new = abs(r - omega.scale(2))
            assert ZERO <= new < r
            edges.append({"from": r.render(), "shift": j + 1, "to": new.render()})
            if new not in seen:
                seen.add(new)
                todo.append(new)

# Root heights for one center. The second center (-gamma) is disjoint.
original = Counter()
for r in seen:
    original[r] += 1
    original[-r] += 1

checks = []
for omega in omegas:
    numerator = Counter({})
    denominator = Counter({})
    for height, multiplicity in original.items():
        numerator[height + omega] += multiplicity
        denominator[height - omega] += multiplicity
    cancelled = numerator & denominator
    reduced_num = numerator - cancelled
    reduced_den = denominator - cancelled
    upper_poles = {h: m for h, m in reduced_den.items() if h > ZERO}
    boundary_poles = {h: m for h, m in reduced_den.items() if h == ZERO}
    assert not upper_poles
    assert not boundary_poles
    assert all(h > ZERO for h in reduced_num)
    assert all(h < ZERO for h in reduced_den)
    assert Counter({-h: m for h, m in reduced_num.items()}) == reduced_den
    checks.append({
        "omega": omega.render(),
        "cancelled_roots_per_center": sum(cancelled.values()),
        "remaining_upper_poles": 0,
        "remaining_boundary_poles": 0,
        "inner_degree_per_center": sum(reduced_num.values()),
        "inner_zero_heights": [
            {"height": h.render(), "multiplicity": m}
            for h, m in sorted(reduced_num.items())
        ],
    })

# The explicit one-shift model: positive heights {omega, 3 omega}.
w = K(Q(1, 10))
raw = Counter({w: 1, -w: 1, w.scale(3): 1, -w.scale(3): 1})
num = Counter({h + w: m for h, m in raw.items()})
den = Counter({h - w: m for h, m in raw.items()})
cancel = num & den
assert num - cancel == Counter({w.scale(4): 1})
assert den - cancel == Counter({-w.scale(4): 1})

result = {
    "arithmetic": "exact rational arithmetic in Q(sqrt(2))",
    "gamma": 2,
    "initial_bad_zero_height": delta.render(),
    "all_zero_heights_less_than_one_half": all(r < K(Q(1, 2)) for r in seen),
    "number_of_nonnegative_heights": len(seen),
    "even_polynomial_degree": 4 * len(seen),
    "height_set": [r.render() for r in sorted(seen)],
    "closure_edges": edges,
    "finite_shift_checks": checks,
    "one_shift_example_verified": True,
    "rank_one_defect_formula": "omega/delta for H(z)=z^2+delta^2, 0<omega<delta",
}
target = Path(__file__).with_name("exact_controls.json")
target.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
print(json.dumps({
    "exact_checks_passed": True,
    "height_count": len(seen),
    "polynomial_degree": 4 * len(seen),
    "shifts_checked": len(checks),
    "output": str(target),
}, indent=2))
