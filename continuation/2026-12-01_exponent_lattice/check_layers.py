"""Exact finite checks for descent-weighted one- and two-pair layers.

The oracle enumerates actual distinct words; it does not use MacMahon's
identity or finite differences.  All descent-indicator weights are checked.
No assertion here identifies the unknown arithmetic weight or bounds D_d.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod


@lru_cache(None)
def words_by_descent(content):
    counts = list(content)
    histogram = Counter()

    def visit(left, last, desc):
        if not left:
            histogram[desc] += 1
            return
        for letter, count in enumerate(counts):
            if count:
                counts[letter] -= 1
                visit(left - 1, letter, desc + (last > letter))
                counts[letter] += 1

    visit(sum(counts), -1, 0)
    return histogram


def between(totals):
    return product(*(range(k + 1) for k in totals))


def actual(totals, mu):
    table = Counter()
    for js in between(totals):
        split = tuple(n for k, j in zip(totals, js) for n in (k - j, j))
        for r, n in words_by_descent(split + mu).items():
            table[js, r] = n
    return table


def gamma_expansion(totals, mu, wrong_difference=False):
    table = Counter()
    for ss in between(tuple(k // 2 for k in totals)):
        # (-z)^s (-1)^s Delta^s = z^s Delta^s (forward Delta).
        t = sum(ss)
        base = words_by_descent(tuple(k - s for k, s in zip(totals, ss)) + mu)
        diff = Counter()
        for r, n in base.items():
            for v in range(t + 1):
                diff[r + v] += n * comb(t, v) * (-1) ** (t - v)
        factors = prod(comb(k - s, s) for k, s in zip(totals, ss))
        if wrong_difference:
            factors *= (-1) ** t
        deg = tuple(k - 2 * s for k, s in zip(totals, ss))
        for aa in between(deg):
            js = tuple(a + s for a, s in zip(aa, ss))
            coeff = factors * prod(comb(l, a) for l, a in zip(deg, aa))
            for r, n in diff.items():
                table[js, r] += coeff * n
    return Counter({key: value for key, value in table.items() if value})


def prefix(k, b):
    # Sum_{j<=b} (-1)^j binom(k,j), k>=1.
    return (-1) ** b * comb(k - 1, b) if 0 <= b < k else 0


def check(group, other_contents, max_degree):
    layers = indicators = rejected = cuts = nonzero_cuts = 0
    for totals in group:
        for mu in other_contents:
            degree = sum(totals) + sum(mu)
            if degree > max_degree:
                continue
            oracle = actual(totals, mu)
            computed = gamma_expansion(totals, mu)
            if oracle != computed:
                raise AssertionError((totals, mu, oracle, computed))
            layers += 1
            # r=0,...,degree-1 for all choices of exponents j.
            indicators += degree * prod(k + 1 for k in totals)
            rejected += oracle != gamma_expansion(totals, mu, True)
            if len(totals) == 1:
                k = totals[0]
                multinomial = factorial(degree) // (factorial(k) * prod(map(factorial, mu)))
                for a in range(k + 1):
                    for b in range(a, k + 1):
                        direct = sum((-1) ** js[0] * n for (js, _), n in oracle.items()
                                     if a <= js[0] <= b)
                        edge = multinomial * (prefix(k, b) - prefix(k, a - 1))
                        if direct != edge:
                            raise AssertionError((k, mu, a, b, direct, edge))
                        cuts += 1
                        nonzero_cuts += bool(direct)
    if not rejected:
        raise AssertionError("sign mutant survived the whole grid")
    return layers, indicators, rejected, cuts, nonzero_cuts


if __name__ == "__main__":
    for name, sizes, mus in [
        ("one-pair", ((k,) for k in range(1, 7)), ((), (1,), (2,), (1, 1))),
        ("two-pair", product(range(1, 5), range(1, 4)), ((), (1,), (2,))),
    ]:
        layers, cells, rejected, cuts, nonzero = check(sizes, mus, 8)
        print(f"PASS {name}: {layers} layers; {cells} exact coefficient/indicator cells;"
              f" wrong difference sign rejected on {rejected} layers")
        if cuts:
            print(f"PASS constant-weight hard cuts: {cuts} intervals;"
                  f" {nonzero} nonzero signed boundary terms")
