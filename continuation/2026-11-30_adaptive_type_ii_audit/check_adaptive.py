"""Exact finite controls for D1, D2 counts and the real-coefficient Vaughan identity.

Logarithms are compared as integer/rational coefficient vectors in log(p),
not as floating-point values. The D2 test is a count/bound, not an
asymptotic proof. No external modules, input files or network are used.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, gcd, isqrt, prod
import json


def require(condition, msg):
    if not condition:
        raise AssertionError(msg)


@cache
def divisors(n):
    return tuple(sorted({d for i in range(1, isqrt(n) + 1) if n % i == 0
                         for d in (i, n // i)}))


@cache
def factors(n):
    rem, p, ans = n, 2, []
    while p * p <= rem:
        count = 0
        while rem % p == 0:
            rem //= p
            count += 1
        if count:
            ans.append((p, count))
        p += 1
    if rem > 1:
        ans.append((rem, 1))
    return tuple(ans)


def mu_factor(n):
    f = factors(n)
    return (-1)**len(f) if all(exp == 1 for _, exp in f) else 0


@cache
def mu_inverse(n):
    return 1 if n == 1 else -sum(mu_inverse(d) for d in divisors(n) if d < n)


def prime_power_base(n):
    f = factors(n)
    return f[0][0] if len(f) == 1 else None


def cut_sum(n, D):
    return sum(mu_inverse(a) for a in divisors(n) if a > D)


def check_radical():
    counts = Counter()
    for n in range(1, 1025):
        M = prod(p for p, _ in factors(n))
        thresholds = sorted(set((F(1, 2), F(7, 3), F(19, 4), F(15, 2), F(n),
                                 *(F(a) for a in divisors(n)))))
        for D in thresholds:
            source = cut_sum(n, D)
            complement = mu_factor(M) * sum(mu_factor(d) for d in divisors(M) if D*d < M)
            require(source == complement, ("D1", n, D, source, complement))
            weak = mu_factor(M) * sum(mu_factor(d) for d in divisors(M) if D*d <= M)
            wrong_rad = mu_factor(n) * sum(mu_factor(d) for d in divisors(n) if D*d < n)
            counts["D1"] += 1
            counts["weak_inequality_rejected"] += source != weak
            counts["raw_n_for_radical_rejected"] += source != wrong_rad
    primes = [p for p in range(2, 114) if factors(p) == ((p, 1),)]
    for D in (F(3), F(11, 2), F(23, 3), F(17), F(63, 2)):
        for p in primes:
            if p <= D:
                continue
            for h in range(1, int(D) + 1):
                require(cut_sum(p*h, D) == -int(h == 1), ("prime/h", p, h, D))
                counts["prime_cofactor"] += 1
    # The sharp cancellation does not pass through a transition ramp for p.
    # Both thresholds lie in [5.5, e*5.5], independent of r.
    smooth = (cut_sum(21, F(11, 2)) + cut_sum(21, F(23, 2))) * F(1, 2)
    require(smooth == F(1, 2) and cut_sum(21, F(11, 2)) == 0, "averaged cutoff twin")
    counts["averaged_cancellation_twin_rejected"] = 1
    require(counts["weak_inequality_rejected"] > 0 and counts["raw_n_for_radical_rejected"] > 0,
            "D1 nulls insensitive")
    return dict(counts)


def independent_lows(n, thresholds):
    return sum((weight for D, weight in thresholds if n <= D), F(0))


def check_vaughan():
    # Independent thresholds, tested both as distinct point masses and as nontrivial mixtures.
    settings = [
        ((3, 1), (7, 1)), ((9, 1), (2, 1)), ((F(9, 2), 1), (F(15, 2), 1))
    ]
    pairs = [((a,), (r,)) for a, r in settings]
    pairs.append((((3, F(1, 3)), (7, F(2, 3))), ((5, F(1, 4)), (9, F(3, 4)))))
    counts = Counter()
    for ath, rth in pairs:
        aLo = [independent_lows(n, ath) for n in range(513)]
        rLo = [independent_lows(n, rth) for n in range(513)]
        for n in range(1, 513):
            expected, parts, bad = Counter(), Counter(), Counter()
            pn = prime_power_base(n)
            if pn:
                expected[pn] = 1
                parts[pn] += rLo[n]
            for a in divisors(n):
                m = mu_inverse(a)
                for p, v in factors(n // a):
                    parts[p] += m * aLo[a] * v
                for r in divisors(n // a):
                    p = prime_power_base(r)
                    if p:
                        parts[p] -= m * aLo[a] * rLo[r]
                        parts[p] += m * (1 - aLo[a]) * (1 - rLo[r])
                        # Change only Type II's second threshold, not the low Lambda terms.
                        bad[p] += m * (1 - aLo[a]) * (rLo[r] - aLo[r])
            require(parts == expected, ("Vaughan", n, ath, rth, parts, expected))
            counts["vaughan_complete_vectors"] += 1
            counts["wrong_TypeII_r_cut_rejected"] += any(bad.values())
            counts["mixed_weight_vectors"] += len(ath) > 1
    require(counts["wrong_TypeII_r_cut_rejected"] > 0, "Vaughan null is insensitive")
    return dict(counts)


def harmonic(n):
    return sum((F(1, q) for q in range(1, n + 1)), F(0))


def check_overlap():
    counts = Counter()
    # Integer [L,Y] replaces the variable support, without transcendental rounding.
    for L, Y, D, Q in ((1, 480, 2, 17), (21, 1000, 3, 23), (43, 1799, 6, 29),
                        (58, 2880, 9, 31), (101, 4096, 11, 47)):
        # Route 1: factor each actual product and use gcd(r, a*q) > 1;
        # here mu(a)!=0 and all variables odd as for contributing chi_4 terms.
        observed, q_only, double = Counter(), Counter(), Counter()
        for n in range(L, Y + 1):
            if n % 2 == 0:
                continue
            for r in divisors(n):
                p = prime_power_base(r)
                if r <= D or p is None:
                    continue
                l = n // r
                for a in divisors(l):
                    q = l // a
                    if a <= D or q > Q or not mu_factor(a) or gcd(r, l) == 1:
                        continue
                    observed[r] += 1
                    q_only[r] += (a % p != 0 and q % p == 0)
                    double[r] += (a % p == 0 and q % p == 0)
        # Route 2: enumerate triples independently via integer interval endpoints;
        # the coarse floor/harmonic majorants upper-bound even the unmasked union.
        for r in range(D + 1, Y + 1):
            p = prime_power_base(r)
            if p is None:
                continue
            av, qv, both = 0, 0, 0
            a_cap, q_cap = 0, 0
            for q in range(1, Q + 1):
                rq = r*q
                a_cap += Y // (rq*p)
                if q % p == 0:
                    q_cap += Y // rq
                for a in range(max(D + 1, (L + rq - 1)//rq), Y//rq + 1):
                    if a*rq % 2 == 0 or mu_inverse(a) == 0:
                        continue
                    in_a, in_q = a % p == 0, q % p == 0
                    av += in_a
                    qv += in_q
                    both += in_a and in_q
            require(observed[r] == av + qv - both and q_only[r] == qv - both
                    and double[r] == both, ("D2 overlap independent routes", r, L, Y))
            analytic_count = F(Y, r*p) * (harmonic(Q) + harmonic(Q // p))
            require(observed[r] <= a_cap + q_cap <= analytic_count <= 2*F(Y, r*p)*harmonic(Q),
                    ("D2 count majorant", r, p, Q, Y))
            counts["D2_prime_power_rows"] += 1
            counts["D2_actual_nonzero_triples"] += observed[r]
            counts["omitting_q_only_triples_lost"] += q_only[r]
            counts["double_intersection_triples"] += both
    for D in (2, 3, 4, 7, 13, 32, 81, 121, 225):
        for p in range(2, 256):
            if factors(p) != ((p, 1),):
                continue
            R = p
            while R <= D:
                R *= p
            tail = F(1, (p - 1)*R)  # sum_{p^nu>D} 1/p^(nu+1)
            budget = F(2, D*p) if p <= D else F(2, p*p)
            require(tail <= budget, ("D2 prime power tail", p, D))
            counts["D2_tail_rows"] += 1
    require(counts["omitting_q_only_triples_lost"] > 0 and counts["double_intersection_triples"] > 0,
            "D2 nulls insensitive")
    return dict(counts)


def check_box_moments():
    """Direct independent-uniform moments versus the truncated-power spline formula."""
    counts = Counter()
    for k in range(2, 11):
        deg = 6
        # Convolve with one Uniform[0,1/k] variable k times in moment coordinates.
        moments = [F(1)] + [F(0)]*deg
        for _ in range(k):
            moments = [sum(comb(m, i)*moments[m-i]*F(1, (i+1)*k**i)
                           for i in range(m+1)) for m in range(deg+1)]
        for m in range(deg+1):
            # Independently integrate x^m times (x-j/k)_+^(k-1) on [0,1].
            integral = F(0)
            for j in range(k+1):
                b = F(j, k)
                integral += (-1)**j * comb(k, j) * sum(
                    comb(m, i)*b**(m-i)*(1-b)**(k+i)/(k+i) for i in range(m+1))
            direct = F(k**k, factorial(k-1))*integral
            require(moments[m] == direct, ("eta box moments", k, m, moments[m], direct))
            counts["two_route_moments"] += 1
        require(moments[0] == 1 and moments[1] == F(1, 2)
                and moments[2] - moments[1]**2 == F(1, 12*k), ("box normalization", k))
        counts["unscaled_box_variance_rejected"] += moments[2] - moments[1]**2 != F(k, 12)
    require(counts["unscaled_box_variance_rejected"] == 9, "box-scale null is insensitive")
    return dict(counts)


if __name__ == "__main__":
    require([mu_inverse(n) for n in (1, 2, 6, 12, 30)] == [1, -1, 1, 0, -1],
            "known-answer Moebius values")
    print(json.dumps({"status": "PASSED", "scope": "finite exact coefficient and count checks only",
                      "radical": check_radical(), "vaughan": check_vaughan(),
                      "overlap": check_overlap(), "box": check_box_moments()}, sort_keys=True))
