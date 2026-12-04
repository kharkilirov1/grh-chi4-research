"""Exact finite checks of the collision weights, independent of the asymptotics."""
from fractions import Fraction as R
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def falling(n, k):
    return prod(n - i for i in range(k)) if n >= k else 0


def success_rec(v, size, cap, U):
    start = tuple(x if i in U else 0 for i, x in enumerate(v))

    @lru_cache(None)
    def rec(left):
        seen = {i for i, c in enumerate(left) if c < start[i]}
        den = sum(c * t for c, t in zip(left, size))
        if not den or sum(size[i] for i in seen) >= cap:
            return R(1)
        total = R(0)
        for i, k in enumerate(left):
            if k and i not in seen:
                nxt = list(left)
                nxt[i] -= 1
                total += R(k * size[i], den) * rec(tuple(nxt))
        return total

    return rec(start)


def labelled(v, size, cap, U):
    # Unlike the recurrence, use full orders of physically distinct copies.
    atoms = [(i, j) for i in U for j in range(v[i])]
    total = R(0)
    norm = R(0)
    for order in permutations(atoms):
        rem, prob = sum(size[i] for i, _ in order), R(1)
        active, success, seen = True, True, set()
        for i, _ in order:
            prob *= R(size[i], rem)
            rem -= size[i]
            if active and i in seen:
                active, success = False, False
            elif active:
                seen.add(i)
                if sum(size[j] for j in seen) >= cap:
                    active = False
        norm += prob
        total += success * prob
    assert norm == 1
    return total


def unmarked_order(v, size, order, p, U):
    # Mellin integral after extracting all occurrences of the minimum integer.
    rem = sum(v[i] * size[i] for i in U)
    w = R(1)
    for i in order:
        w *= R(size[i], rem)
        rem -= size[i]
    return w * R(size[p], rem)


def by_paths(v, size, cap, U):
    total = R(0)
    ids = [i for i in U if v[i]]
    for k in range(1, len(ids) + 1):
        for q in combinations(ids, k):
            if sum(size[i] for i in q) >= cap:
                continue
            for p in q:
                m = prod(falling(v[i], 1 + (i == p)) for i in q)
                if m:
                    total += m * sum(unmarked_order(v, size, o, p, U)
                                     for o in permutations(q))
    return 1 - total


def success_old(v, size, budget, cap, spectral):
    def rec(ids, phys, spec):
        if not ids or phys >= cap or spec >= spectral:
            return R(1)
        den = sum(v[i] * size[i] for i in ids)
        return sum((R(size[i], den) *
                    rec(ids - {i}, phys+size[i], spec+budget[i]))
                   for i in ids if v[i] == 1)
    return rec({i for i in range(len(v)) if v[i]}, 0, 0)


def probability_tests():
    cases = 0
    size = (2, 3, 7)
    for v in product(range(3), repeat=3):
        for U in ({0, 1, 2}, {0, 2}, {1}):
            for cap in (1, 4, 8, 18):
                a = success_rec(v, size, cap, U)
                assert 0 <= a <= 1
                assert a == labelled(v, size, cap, U)
                assert a == by_paths(v, size, cap, U)
                if any(v[i] >= 2 for i in U) and sum(size[i] for i in U if v[i]) < cap:
                    assert a == 0
                cases += 1
    # With a repeat and one giant all algorithms are genuinely nontrivial.
    v, U = (2, 2, 1), {0, 1, 2}
    a = success_rec(v, size, 7, U)
    assert R(7, 17) < a < 1    # giant first suffices, but is not necessary
    # Old spectral stop can succeed where the new radical stop cannot.
    old = success_old((2, 1), (2, 3), (0, 1), 6, 1)
    new = success_rec((2, 1), (2, 3), 6, {0, 1})
    assert old == R(3, 7) and new == 0
    # Ignoring the alphabet restriction counts a large M prime incorrectly.
    assert success_rec((2, 1), (2, 30), 20, {0}) == 0
    assert success_rec((2, 1), (2, 30), 20, {0, 1}) > 0
    print(f"PASS: {cases} stopping laws: labelled orders = recursion = marked paths.")
    print(f"Null twins: old spectral success {old} vs radical {new}; "
          f"giant-first 7/17 vs exact {a}; wrong alphabet rejected.")


def minimal_tests():
    size = (2, 5, 11, 17)
    U = set(range(4))
    count = 0
    for k in range(1, len(U)+1):
        for q in combinations(U, k):
            for p in q:
                v = tuple(int(i in q) + int(i == p) for i in range(4))
                scalar = sum(unmarked_order(v, size, o, p, U) for o in permutations(q))
                # Independently compute probability last atom is one of the two p's.
                labels = [(i, j) for i in q for j in range(v[i])]
                actual = R(0)
                for seq in permutations(labels):
                    if seq[-1][0] != p:
                        continue
                    rem, w = sum(size[i] for i, _ in seq), R(1)
                    for i, _ in seq:
                        w *= R(size[i], rem)
                        rem -= size[i]
                    actual += w
                assert 0 < scalar <= R(1, 2) and actual == 2 * scalar
                if k == 1:
                    assert scalar == R(1, 2) and actual == 1
                count += 1
    print(f"PASS: {count} extracted minimal integers; scalar mass = event/2.")


def local_tests():
    # Compare coefficients of y^l BEFORE the common e^(-y) factor, so
    # also works with cutoffs and with a prescribed correction degree r.
    count = 0
    allowed_sets = [{0, 2, 3, 5}, {1}, set(range(9)), {4, 5, 6, 7, 8}]
    for r, m, l, A in product(range(6), (1, 2), range(9), allowed_sets):
        lhs = R(falling(r+l, m), factorial(l)) if l in A else R(0)
        rhs = sum(R(comb(m, i)*falling(r, m-i), factorial(l-i))
                  for i in range(min(m, l)+1) if l in A)
        assert lhs == rhs
        for i in range(m + 1):
            if falling(r, m-i):
                assert r+i >= m        # exactly the extracted physical degree
        count += 1
    assert falling(2, 2) == 2 and falling(0, 2) == 0  # omission of a is detected
    assert falling(2, 2) != 2**2                      # no replacement
    print(f"PASS: {count} marked Euler coefficients incl. filters and a-part; "
          "ordinary square and dropped correction rejected.")


if __name__ == "__main__":
    probability_tests()
    minimal_tests()
    local_tests()
