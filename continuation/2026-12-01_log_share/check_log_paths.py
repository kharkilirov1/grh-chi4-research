"""Exact finite oracles for logarithmic size selection, not an asymptotic test.

Formal positive sizes replace log(p) only in the rational finite oracle; the
stopping algebra is valid for arbitrary positive sizes.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def stop_rec(v, size, budget, cap1, cap2):
    def recur(remaining, physical, spectral):
        if physical >= cap1 or spectral >= cap2 or not remaining:
            return Q(1)
        total = sum(v[i]*size[i] for i in remaining)
        return sum(Q(size[i], total) *
                   recur(remaining - {i}, physical+size[i], spectral+budget[i])
                   for i in remaining if v[i] == 1)
    return recur({i for i, k in enumerate(v) if k}, 0, 0)


def full_orders(v, size, budget, cap1, cap2):
    keys = [i for i, k in enumerate(v) if k]
    mass = [a*b for a, b in zip(v, size)]
    total_success, all_orders = Q(0), Q(0)
    for order in permutations(keys):
        weight, rem = Q(1), sum(mass)
        for i in order:
            weight *= Q(mass[i], rem)
            rem -= mass[i]
        all_orders += weight
        a, b, ok = 0, 0, True
        for i in order:
            if v[i] >= 2:
                ok = False
                break
            a, b = a+size[i], b+budget[i]
            if a >= cap1 or b >= cap2:
                break
        if ok:
            total_success += weight
    assert all_orders == 1
    return total_success


def fail_paths(v, size, budget, cap1, cap2):
    simple = [i for i,k in enumerate(v) if k == 1]
    total = sum(n*a for n,a in zip(v,size))
    bad = sum(n*a for n,a in zip(v,size) if n >= 2)
    fail = Q(0)
    for length in range(len(simple)+1):
        for path in permutations(simple, length):
            # Both stopping quantities are monotone: full prefix suffices.
            if sum(size[i] for i in path) >= cap1 or sum(budget[i] for i in path) >= cap2:
                continue
            if not bad:
                continue
            rem, weight = total, Q(1)
            for i in path:
                weight *= Q(size[i],rem)
                rem -= size[i]
            fail += weight*Q(bad,rem)
    return fail


def path_tests():
    sizes = (1, 2, 3, 5)
    costs = (Q(1,2), 0, Q(1,3), Q(1,4))
    checks = 0
    for v in product(range(3), repeat=4):
        for cap1,cap2 in ((2,Q(1,4)),(4,Q(2,3)),(20,Q(5,4)),(6,Q(2))):
            p = stop_rec(v,sizes,costs,cap1,cap2)
            assert 0 <= p <= 1
            assert full_orders(v,sizes,costs,cap1,cap2) == p
            assert fail_paths(v,sizes,costs,cap1,cap2) == 1-p
            checks += 1
    a = stop_rec((1,1,2),(1,2,3),(0,0,0),3,10)
    assert a == Q(5,84) and a != Q(4,81)  # stale denominator
    b = stop_rec((1,2),(1,3),(2,0),10,1)
    assert b == Q(1,7) and stop_rec((1,2),(1,3),(0,0),10,1) == 0
    assert stop_rec((2,2,2),(1,2,3),(1,1,1),4,1) == 0
    return checks


def group_tests():
    vals = (Q(1,5),-Q(1,7),Q(1,13),-Q(1,19),Q(1,29))
    target = (0,2)
    checks = 0
    for j in range(6):
        direct = sum(prod(-vals[k] for k in subset) for subset in combinations(range(5),j)
                     if all(k in subset for k in target))
        rem = [k for k in range(5) if k not in target]
        same = (prod(-vals[k] for k in target) *
                sum(prod(-vals[k] for k in subset)
                    for subset in combinations(rem,j-len(target)))) if j >= len(target) else 0
        assert direct == same
        if j == 2:
            assert direct != 1  # reducing the degree but dropping marked factors
        checks += 1
    # First excess layer in the actual LP model, before the common character.
    n, k = 5, 6
    c = 1-sum((-1)**j*comb(n+1,j+1)*(-j)**k for j in range(n+1))
    assert c == factorial(k)
    assert Q(c,prod(factorial(v) for v in (2,2,2))) == 90
    assert Q(c,prod(factorial(v) for v in (1,2,3))) == 60
    return checks


if __name__ == "__main__":
    print(f"PASS: {path_tests()} exact stopping laws by recursion, full orders, first failure.")
    print("Null twins: stale denominator 4/81 != 5/84; missing spectral stop 0 != 1/7.")
    print(f"PASS: {group_tests()} marked polynomial layers and two exact excess coefficients.")
    print("Scope: finite identities only; no numerical certificate of the infinite bound.")
