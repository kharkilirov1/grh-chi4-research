"""Exact finite witnesses for the clocks, Lambert cancellation and the sign threshold."""

from collections import Counter
from math import comb, isqrt
from random import Random


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def mobius_table(limit):
    # Independent arithmetic construction by factoring, not Dirichlet inversion.
    mu = [0, 1]
    for n in range(2, limit + 1):
        p = next((j for j in range(2, isqrt(n) + 1) if n % j == 0), n)
        mu.append(0 if (n // p) % p == 0 else -mu[n // p])
    return mu


def convolution(a, b):
    limit = len(a) - 1
    result = [0] * (limit + 1)
    for d in range(1, limit + 1):
        for t in range(1, limit // d + 1):
            result[d * t] += a[d] * b[t]
    return result


def first_hit(n, limit, symmetric):
    alive = Counter({0: 1})
    hits = [0]
    for _ in range(limit):
        hit = 0
        survivors = Counter()
        for x, count in alive.items():
            for y in (x - 1, x + 1):
                if y == n or (symmetric and y == -n):
                    hit += count
                else:
                    survivors[y] += count
        hits.append(hit)
        alive = survivors
    return hits


def ballot(n, j):
    if j < n or (j - n) % 2:
        return 0
    numerator = n * comb(j, (j - n) // 2)
    assert numerator % j == 0
    return numerator // j


def transform(columns, a):
    return [
        sum(columns[n][j] * a[n] for n in range(1, j + 1))
        for j in range(1, len(a))
    ]


def check_clocks(limit, mu, character, m_coeff):
    u = [None]
    v = [None]
    for n in range(1, limit + 1):
        u.append(first_hit(n, limit, symmetric=True))
        one_sided = first_hit(n, limit, symmetric=False)
        v.append([0] + [ballot(n, j) for j in range(1, limit + 1)])
        assert one_sided == v[n], n
    for n in range(1, limit + 1):
        for j in range(1, limit + 1):
            expected = 2 * sum(chi(r) * v[r * n][j]
                               for r in range(1, j // n + 1))
            assert u[n][j] == expected, (n, j)
    assert u[1][3] == 0 and 2 * v[1][3] == 2, "two-sided != twice one-sided"
    delta = [0, 1] + [0] * (limit - 1)
    assert convolution(m_coeff, character) == delta
    assert convolution(mu, character) != delta, "dropping chi from M must fail"
    rng = Random(1504)
    tables = [delta, mu, character, m_coeff] + [
        [0] + [rng.randint(-7, 7) for _ in range(limit)] for _ in range(24)
    ]
    for a in tables:
        assert transform(u, convolution(a, m_coeff)) == [
            2 * x for x in transform(v, a)
        ]
    assert transform(u, convolution(delta, mu)) != [
        2 * x for x in transform(v, delta)
    ]
    print(f"C1: {limit**2} exact path/ballot and two-sided comparisons; "
          f"{len(tables)} exact table intertwining checks; unsigned control rejected.")


def multiply(a, b):
    limit = len(a) - 1
    result = [0] * (limit + 1)
    for j, x in enumerate(a):
        if x:
            for h, y in enumerate(b[:limit + 1 - j]):
                result[j + h] += x * y
    return result


def w(n, m):
    return comb((n + m - 2) // 2, m - 1) if n >= m and (n - m) % 2 == 0 else 0


def check_phases(limit, mu, character, m_coeff):
    # Coefficients of (15), with separate direct expansion of the odd monomials.
    lambert = [0] * (limit + 1)
    for d in range(1, limit + 1):
        for j in range((limit // d + 1) // 2):
            lambert[d * (2 * j + 1)] += m_coeff[d] * (-1)**j
    assert lambert == [0, 1] + [0] * (limit - 1)
    assert convolution(mu, character)[3] != lambert[3]

    # Exact nontrivial conjugate phases: n -> i^v_3(n) over F_101.
    # This tests the character algebra, not the size of real-gamma phases.
    field, i = 101, 10
    assert i * i % field == field - 1
    twist = [0] + [1] * limit
    for n in range(3, limit + 1, 3):
        twist[n] = i * twist[n // 3] % field
    plus = [m_coeff[n] * twist[n] % field for n in range(limit + 1)]
    minus = [0] + [
        m_coeff[n] * pow(twist[n], -1, field) % field for n in range(1, limit + 1)
    ]
    assert plus != minus
    a = convolution(plus, minus)
    untwisted = convolution(m_coeff, m_coeff)
    assert (a[3] - untwisted[3]) % field != 0
    rejected = False
    count = 0
    for m in (3, 5, 7, 11):
        power = [1] + [0] * limit
        for _ in range(m):
            power = multiply(power, character)
        for cutoff in (1, 3, 11, limit):
            actual = [0] * (limit + 1)
            for d in range(1, cutoff + 1):
                for h in range(1, limit // d + 1):
                    actual[d * h] += a[d] * power[h]
            for n in range(1, limit + 1, 2):
                expected = sum(a[d] * chi(d) * w(n // d, m)
                               for d in range(1, cutoff + 1) if n % d == 0)
                got = chi(n) * chi(m) * actual[n]
                assert (got - expected) % field == 0, (m, cutoff, n)
                wrong = sum(a[d] * w(n // d, m)
                            for d in range(1, cutoff + 1) if n % d == 0)
                rejected |= (got - wrong) % field != 0
                count += 1
    assert rejected, "omitting chi(d) must fail for the tested phases"
    print(f"(15): exact Lambert coefficients 1..{limit}; P1: {count} phase checks "
          "in F_101; dropping signed phases rejected.")


def check_threshold():
    m, q = 11, 1_000_000_007
    assert q > m and all(q % p for p in range(2, isqrt(q) + 1))
    n = 3 * q
    critical = 3**(m - 1)
    # n is squarefree; four divisors, no table up to n or k needed.
    exponents = ((1, 0), (3, 1), (q, 1), (n, 2))

    def a(k, output, divisors):
        return sum((-k)**omega * w(output // d, m) for d, omega in divisors)

    at = a(critical, n, exponents)
    over = a(critical + 1, n, exponents)
    assert at == w(n, m) - critical * w(q, m) > 0
    assert over == at - w(q, m) < 0
    assert a(critical + 1, q, ((1, 0), (q, 1))) == w(q, m) > 0
    assert a(critical + 1, n, ((1, 0),)) > 0, "cutoff can hide the negative sign"
    print(f"P2 sampled at q={q} prime, n={n}, m={m}: "
          f"A_{{k={critical}}}={at}; A_{{k={critical + 1}}}={over}; "
          "prime q at k above threshold positive.")


if __name__ == "__main__":
    limit = 72
    mu = mobius_table(limit)
    character = [chi(n) for n in range(limit + 1)]
    m_coeff = [x * y for x, y in zip(mu, character)]
    check_clocks(limit, mu, character, m_coeff)
    check_phases(limit, mu, character, m_coeff)
    check_threshold()
