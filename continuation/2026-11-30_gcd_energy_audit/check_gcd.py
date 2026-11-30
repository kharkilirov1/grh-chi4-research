"""Deterministic stdlib checks for finite G2,G3,G5,G6,G8 and the phase obstruction.

Predictions and mutation controls were frozen in GCD_ENERGY_RU.md §6.
No sampled arithmetic energy or quadrature stands in for the analytic limit.
"""
import json
import math
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache


@lru_cache(None)
def factor(n):
    """Trial division on positive integers. Output (prime, exponent) pairs."""
    out = []
    p = 2
    while p * p <= n:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        if e:
            out.append((p, e))
        p += 1
    if n > 1:
        out.append((n, 1))
    return tuple(out)


@lru_cache(None)
def mu(n):
    return 0 if any(e > 1 for _, e in factor(n)) else (-1) ** len(factor(n))


def chi(n):
    return (0, 1, 0, -1)[n % 4]


@lru_cache(None)
def inverse_root(n):
    """Return (r,c), exactly 1/sqrt(n)=c sqrt(r), r squarefree."""
    r = math.prod(p for p, e in factor(n) if e % 2)
    return r, Q(1, r * math.isqrt(n // r))


def divisors_from(primes):
    ds = [1]
    for p in primes:
        ds += [p * d for d in ds]
    return ds


def nz(d):
    return {k: v for k, v in d.items() if v}


def check_g2(N, D):
    # Actual pair of finite-test weights alpha(log(a/D)) and its log derivative:
    # alpha(w)=P(exp(w)-1), P=10y³-15y⁴+6y⁵, clamped to 0 and 1 outside (0,log 2).
    @lru_cache(None)
    def weights(a):
        y = Q(a, D) - 1
        if not 0 < y < 1:
            return int(y >= 1), 0
        return y**3 * (10-15*y+6*y*y), (1+y)*30*y*y*(1-y)**2

    def test(a, b):
        return -2 * weights(a)[1] * weights(b)[0] * Q(min(a, b), max(a, b))

    direct = defaultdict(Q)
    for a in range(1, N+1):
        for b in range(1, N+1):
            s = mu(a)*mu(b)*chi(a*b)
            if s:
                r, c = inverse_root(a*b)
                direct[r] += c * s * test(a, b)

    def grouped(mode):
        out = defaultdict(Q)
        for m in range(1, N+1):
            for n in range(1, N+1):
                s = mu(m)*mu(n)*chi(m*n)
                if not s or math.gcd(m, n) != 1:
                    continue
                r, c = inverse_root(m*n)
                stop = N//m if mode == "lose_b_cutoff" else N//max(m, n)
                for g in range(1, stop+1):
                    if mu(g) and (math.gcd(g, 2*m*n) == 1 or mode == "lose_g_coprimality"):
                        out[r] += c/g * s * test(g*m, g*n)
        return nz(out)

    direct = nz(direct)
    exact = grouped("exact")
    assert direct and direct == exact
    bad_cut, bad_cop = grouped("lose_b_cutoff"), grouped("lose_g_coprimality")
    assert bad_cut != direct and bad_cop != direct
    def diff_witness(wrong):
        key = next(k for k in sorted(direct.keys() | wrong.keys()) if direct.get(k, 0) != wrong.get(k, 0))
        return {"radical": key, "delta": str(wrong.get(key, 0) - direct.get(key, 0))}
    return {"N": N, "D": D, "nonzero_radicals": len(direct),
            "dropped_b_cutoff": diff_witness(bad_cut), "dropped_g_coprimality": diff_witness(bad_cop)}


def atan_interval(inv, k):
    s = sum((Q((-1)**j, (2*j+1)*inv**(2*j+1)) for j in range(k)), Q(0))
    next_s = s + Q((-1)**k, (2*k+1)*inv**(2*k+1))
    return min(s, next_s), max(s, next_s)


def pi_interval():
    # Machin: π=16 arctan(1/5)-4 arctan(1/239); alternating-series bounds.
    x, y = atan_interval(5, 9), atan_interval(239, 4)
    return 16*x[0] - 4*y[1], 16*x[1] - 4*y[0]


def check_g3():
    plo, phi = pi_interval()
    assert Q(314159265358, 10**11) < plo < phi < Q(314159265360, 10**11)
    rows = []
    for q in (1, 3, 15, 105, 1155):
        delta = math.prod(Q(p, p+1) for p, _ in factor(q))
        lo, hi = 4*delta/phi**2, 4*delta/plo**2
        divs = divisors_from([p for p, _ in factor(2*q)])
        for x in (100, 1024, 10000):
            m = math.isqrt(x)
            # Direct sieve uses divisibility by squares, not the Mobius coefficient route.
            squares = {j for s in range(2, m+1) for j in range(s*s, x+1, s*s)}
            count = sum(n not in squares and math.gcd(n, 2*q) == 1 for n in range(1, x+1))
            counts2 = sum(mu(h) * sum(mu(r)*(x//(h*h*r)) for r in divs)
                          for h in range(1, m+1) if math.gcd(h, 2*q) == 1)
            assert counts2 == count
            err_upper = max(abs(count-x*lo), abs(count-x*hi))
            bound = (len(divs)+2)*m
            assert m*m == x and err_upper <= bound
            rows.append({"q": q, "x": x, "N_Q": count, "error_bound": bound,
                         "abs_error_upper_milli": math.ceil(1000*err_upper)})
            if q == 1 and x == 10000:
                wrong_min = x * 6/phi**2 - count
                assert wrong_min > bound
                bad = {"q": q, "x": x, "allowed": bound, "wrong_abs_error_floor": math.floor(wrong_min)}
    return {"squarefree_counts": rows, "wrong_even_factor": bad}


def shift_poly(poly, v):
    return [sum(Q(math.comb(k, j))*poly[k]*v**(k-j) for k in range(j, len(poly)))
            for j in range(len(poly))]


def integral_product(f, g, a, b):
    return sum(c*d*(b**(j+k+1)-a**(j+k+1))/(j+k+1)
               for j, c in enumerate(f) for k, d in enumerate(g))


def I(v):
    # Independent argument-space test for G5: P(w), not P(exp(w)-1).
    P = list(map(Q, (0, 0, 0, 10, -15, 6)))
    dP = [k*P[k] for k in range(1, len(P))]
    nodes = sorted({Q(0), Q(1), *(x for x in (-v, 1-v) if 0 < x < 1)})
    result = Q(0)
    for a, b in zip(nodes, nodes[1:]):
        w = (a+b)/2+v
        g = [Q(0)] if w <= 0 else [Q(1)] if w >= 1 else shift_poly(P, v)
        result += integral_product(dP, g, a, b)
    return result


def check_g5():
    vs = list(map(Q, (-2, -1, "-3/5", "-1/4", 0, "1/4", "3/5", 1, 2)))
    assert all(I(v) + I(-v) == 1 for v in vs)
    assert I(Q(0)) == Q(1, 2) and I(Q(2)) == 1
    fake = 2*I(Q(1, 4))
    assert fake != 1
    return {"values": {str(v): str(I(v)) for v in vs}, "twice_unreflected": str(fake)}


def check_euler(ps, limit=400):
    ds = divisors_from(ps)
    # A frequency u/v is written in lowest terms; each coefficient is represented
    # by the rational multiplying sqrt(uv). The stored key fixes the radical.
    direct = {}
    for m in ds:
        for n in ds:
            if math.gcd(m, n) != 1:
                continue
            radical, c = inverse_root(m*n)
            assert radical == m*n
            density = math.prod(Q(p, p+1) for p, _ in factor(m*n))
            direct[n, m] = mu(m)*mu(n)*chi(m*n)*c*density
    product = {(1, 1): Q(1)}
    for p in ps:
        new = dict(product)
        for (u, v), c in product.items():
            for key in ((u*p, v), (u, v*p)):
                assert key not in new
                new[key] = -Q(chi(p), p+1)*c
        product = new
    assert direct == product and len(direct) == 3**len(ps)
    bad_drop = {k: c for k, c in product.items() if k[0] % ps[-1] and k[1] % ps[-1]}
    assert bad_drop != direct

    normsq = defaultdict(Q)
    denom = math.prod(Q(p+1, p) for p in ps)
    for h in ds:
        for k in ds:
            g = math.gcd(h, k)
            u, v = h//g, k//g
            r, c = inverse_root(h*k)
            assert r == u*v
            normsq[u, v] += mu(h)*chi(h)*mu(k)*chi(k)*c
    assert {key: c/denom for key, c in normsq.items()} == direct
    assert normsq[1, 1] == denom != direct[1, 1] == 1

    def sieve_value(n, divisors):
        return sum(mu(h)*chi(h)*chi(n//h) for h in divisors if n % h == 0)
    primorial = math.prod(ps)
    expected = [chi(n) if math.gcd(n, primorial) == 1 else 0 for n in range(1, limit+1)]
    filtered = [sieve_value(n, ds) for n in range(1, limit+1)]
    assert filtered == expected and filtered[0] == 1 and all(filtered[p*p-1] == 0 for p in ps)
    omit_last = divisors_from(ps[:-1])
    assert sieve_value(ps[-1], omit_last) != filtered[ps[-1]-1]
    return {"primes": ps, "G6_frequencies": len(direct), "G8_pre_reduction_pairs": len(ds)**2,
            "G8_finite_exclusion_n": limit, "sieve_nonzero": sum(x != 0 for x in filtered),
            "G6_omitted_prime_wrong_terms": len(direct)-len(bad_drop),
            "G8_unnormalized_constant": str(denom), "G8_omitted_prime_value": sieve_value(ps[-1], omit_last)}


def check_phase():
    # The integer powers trap 11 log(5)/log(3)-16 in (0,2/15).
    assert 3**16 < 5**11 and 5**15 < 3**22
    assert Q(11*22, 15)-16 == Q(2, 15) < Q(1, 3)
    a, b = Q(43, 100), Q(37, 100)
    assert (4*a)**2 < 3 < 4**2 and (6*b)**2 < 5 < 6**2
    explicit = 1-2*a-b+a*b
    limit = 1-2*a-2*b+2*a*b
    assert explicit == Q(-709, 10000) < 0 and limit == Q(-1409, 5000) < explicit
    full = divisors_from((3, 5))
    lost = sorted((n, m) for n in full for m in full if math.gcd(n, m) == 1 and max(n, m) > 5)
    assert lost == [(1, 15), (15, 1)] and 2**2*3 < 4**2 and 2**2*5 < 6**2
    return {"frequency": "11*pi/log(3)", "upper_W": str(explicit), "limiting_upper_W": str(limit),
            "omitted_frequencies": lost, "integer_gaps": [5**11-3**16, 3**22-5**15]}


def diagnostics_rankin():
    # Float diagnostics of the two finite log products, not an all-d proof of G7.
    rows = []
    for d in (128, 512, 2048):
        L = math.log(d)
        y = math.floor(d*d/L**4)
        ps = [p for p in range(3, y+1) if factor(p) == ((p, 1),)]
        small = sum(math.log1p(4/math.sqrt(p)) for p in ps)
        big = sum(math.log1p((1+p**(1/L))/math.sqrt(p)) for p in ps)
        assert small <= 8*math.sqrt(y) and big <= 2*(1+math.exp(2))*math.sqrt(y)
        rows.append({"d": d, "Y": y, "num_odd_primes": len(ps),
                     "small_log_product": round(small, 7), "rankin_log_product": round(big, 7)})
    return rows


def main():
    if not __debug__:
        raise RuntimeError("assertions are required; do not run with -O")
    print(json.dumps({
        "status": "PASSED", "scope": "exact finite objects except labeled float diagnostics",
        "G2_symmetric_gcd": [check_g2(35, 4), check_g2(63, 8)],
        "G3_density": check_g3(), "G5_profile": check_g5(),
        "G6_G8": [check_euler(ps) for ps in ((3,), (3, 5), (3, 5, 7), (3, 5, 7, 11, 13))],
        "size_cutoff_counterexample": check_phase(), "G7_float_diagnostics": diagnostics_rankin()
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
