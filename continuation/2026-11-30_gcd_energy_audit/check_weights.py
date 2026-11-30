#!/usr/bin/env python3
"""Exact finite witnesses for the weights. Stdlib only; no writes, seeds or network.

Frozen oracle: D_t agrees with genuine Dirichlet powers and D_{1/2}*D_{1/2}=1
(the constant-one arithmetic function), A7 agrees coefficientwise with squarefree
subsets even above their maximal cardinality, A11 reproduces degree <= M but not
x^(M+1), the B4 prefix is exact and not a global identity. All five explicit
sign/index/normalization mutations below must be detected. See the two RU notes.
"""
import json
from fractions import Fraction
from itertools import combinations
from math import comb, factorial, prod


def factors(n):
    fs = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            fs[p] = fs.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        fs[n] = 1
    return fs


def mu(n):
    fs = factors(n)
    return 0 if max(fs.values(), default=0) > 1 else (-1) ** len(fs)


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def d_weight(t, n):
    return prod((prod((t + h for h in range(v)), start=Fraction(1))
                 / factorial(v) for v in factors(n).values()), start=Fraction(1))


def conv(x, y):
    n = len(x) - 1
    z = [0] * (n + 1)
    for a in range(1, n + 1):
        if x[a]:
            for b in range(1, n // a + 1):
                z[a * b] += x[a] * y[b]
    return z


def compact(v):
    return {n: val for n, val in v.items() if val}


def dict_conv(x, y):
    z = {}
    for a, c in x.items():
        for b, d in y.items():
            ab = a * b
            z[ab] = z.get(ab, 0) + c * d
    return compact(z)


def multiplicities(k, j=1):
    if not k:
        yield ()
    elif j <= k:
        for m in range(k // j + 1):
            for tail in multiplicities(k - m * j, j + 1):
                yield (m,) + tail


def require(condition, name):
    if not condition:
        raise AssertionError(name)


def check_d():
    n = 128
    e = [0, 1] + [0] * (n - 1)
    ones = [0] + [1] * n
    mus = [0] + [mu(i) for i in range(1, n + 1)]
    comparisons = 0
    bad = 0
    for t in (-3, -1, 0, 1, 2, 4):
        right = e
        for _ in range(abs(t)):
            right = conv(right, ones if t > 0 else mus)
        for i in range(1, n + 1):
            value = d_weight(Fraction(t), i)
            require(value == right[i], "signed/integer Dirichlet power")
            # Deliberately substitute a falling for a rising factorial.
            mut = prod((prod((Fraction(t - h) for h in range(v)), start=Fraction(1))
                        / factorial(v) for v in factors(i).values()), start=Fraction(1))
            bad += mut != right[i]
            comparisons += 1
    half = [0] + [d_weight(Fraction(1, 2), i) for i in range(1, n + 1)]
    require(conv(half, half) == ones, "half-power")
    require(bad > 0, "falling-factorial mutation survived")
    return {"limit": n, "integer_args": [-3, -1, 0, 1, 2, 4], "integer_coefficients": comparisons,
            "half_power_coefficients": n, "falling_factorial_mismatches": bad}


def check_a7():
    ps = (3, 5, 7, 11)
    bad = 0
    coords = 0
    partitions = []
    for k in range(7):
        # sqrt(n) is common to all contributions to the same atom log(n).
        direct = {prod(S): (-1) ** k * prod(chi(p) for p in S) for S in combinations(ps, k)}
        rhs = {}
        mut = {}
        weight = Fraction()
        part_count = 0
        seen = set(direct)
        for mult in multiplicities(k):
            part_count += 1
            den = prod(j ** m * factorial(m) for j, m in enumerate(mult, 1))
            sign = (-1) ** sum((j - 1) * m for j, m in enumerate(mult, 1))
            weight += Fraction(1, den)
            cur = {1: 1}
            for j, m in enumerate(mult, 1):
                power = {p ** j: chi(p) ** j for p in ps}
                for _ in range(m):
                    cur = dict_conv(cur, power)
            for i, v in cur.items():
                seen.add(i)
                term = Fraction((-1) ** k * v, den)
                rhs[i] = rhs.get(i, 0) + sign * term
                mut[i] = mut.get(i, 0) + term
        require(compact(rhs) == direct and weight == 1, "A7")
        bad += sum(mut.get(i, 0) != direct.get(i, 0) for i in seen)
        coords += len(seen)
        partitions.append(part_count)
    require(bad > 0, "A7 missing-cycle-sign mutation survived")
    return {"primes": ps, "k_range": [0, 6], "partitions_by_k": partitions,
            "arithmetic_atoms_compared": coords, "missing_cycle_sign_mismatches": bad}


def check_a11():
    cases = costs = bad = off_degree = 0
    for m in range(11):
        weights = [(-1) ** j * comb(m + 1, j + 1) for j in range(m + 1)]
        costs += sum(abs(w) for w in weights) == 2 ** (m + 1) - 1
        for d in range(m + 1):
            expected = (-1) ** d
            require(sum(w * j ** d for j, w in enumerate(weights)) == expected, "A11 monomial")
            bad += sum((-1) ** j * comb(m, j + 1) * j ** d for j in range(m + 1)) != expected
            cases += 1
        off_degree += sum(w * j ** (m + 1) for j, w in enumerate(weights)) != (-1) ** (m + 1)
    require(costs == off_degree == 11 and bad > 0, "A11 bound or negative controls")
    return {"M_range": [0, 10], "basis_polynomials": cases, "weight_costs": costs,
            "degree_above_bound_rejected": off_degree, "shifted_binomial_mismatches": bad}


def check_b3():
    ps = (2, 3, 5, 7, 11)
    out = bad = 0
    for j in range(11):
        for p in ps:
            a = chi(p)
            coeffs = [1, j * a, 0]
            for _ in range(j):
                coeffs = [coeffs[0], coeffs[1] - a * coeffs[0], coeffs[2] - a * coeffs[1]]
            require(coeffs[:2] == [1, 0] and coeffs[2] == -(j * (j + 1) // 2) * a * a, "B3")
            bad += coeffs[2] != -(j * (j - 1) // 2) * a * a
            out += 1
    require(bad > 0, "B3 falling quadratic mutation survived")
    return {"primes": ps, "j_range": [0, 10], "local_factors": out, "wrong_quadratic_mismatches": bad}


def check_b4():
    n = 512
    e = [0, 1] + [0] * (n - 1)
    ch = [chi(i) for i in range(n + 1)]
    exact = [0] + [chi(i) * mu(i) for i in range(1, n + 1)]
    require(conv(ch, exact) == e, "Dirichlet identity")
    prefix = ident = bad = beyond = 0
    for y in (1, 2, 3, 5, 7):
        for tail in (0, 1):
            p = [v if i <= y else 0 for i, v in enumerate(exact)]
            if tail:
                # Deliberately arbitrary tail: initial agreement is the only hypothesis.
                p[y+1:y+3] = [2, -3]
            f = [a - b for a, b in zip(e, conv(ch, p))]
            q = [0] * (n + 1)
            power = e
            for m in range(4):
                drop_last = q.copy()
                q = [a + b for a, b in zip(q, conv(p, power))]
                power = conv(f, power)
                require(conv(ch, q) == [a - b for a, b in zip(e, power)], "B4 identity")
                ident += n
                top = min(n, y ** (m + 1))
                require(q[1:top+1] == exact[1:top+1] and not any(power[1:top+1]), "B4 prefix")
                bad += sum(drop_last[i] != exact[i] for i in range(1, top + 1))
                beyond += sum(q[i] != exact[i] for i in range(top + 1, n + 1))
                prefix += top
    require(bad > 0 and beyond > 0, "B4 final power or full-inverse mutation survived")
    return {"limit": n, "Y_values": [1, 2, 3, 5, 7], "M_range": [0, 3], "tail_modes": 2,
            "identity_coefficients": ident, "initial_coefficients": prefix,
            "last_term_omitted_mismatches": bad, "mismatches_outside_guaranteed_prefix": beyond}


def main():
    print(json.dumps({"status": "PASSED", "D": check_d(), "A7": check_a7(), "A11": check_a11(),
                      "B3_local": check_b3(), "B4": check_b4()},
                     ensure_ascii=True, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
