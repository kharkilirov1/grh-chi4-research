"""Independent finite checks for H1–H4; no L-zero data and no third-party packages."""
from fractions import Fraction as F
from math import comb, factorial, fsum, log
import json


def require(ok, name):
    if not ok:
        raise AssertionError(name)


def atanh_log_bounds(t, terms):
    """log((1+t)/(1-t)), 0<=t<=1/3; bound the omitted positive series."""
    require(0 <= t <= F(1, 3), "log range reduction")
    t2, power, total = t*t, t, F(0)
    for j in range(terms):
        total += 2*power/(2*j+1)
        power *= t2
    return total, total + 2*power/((2*terms+1)*(1-t2))


def scalar_bounds(n, log2, terms, scale):
    """Outward integer bounds, in units 1/scale, for (1+log n)/n."""
    k = n.bit_length()-1
    base = 1 << k
    lo, hi = atanh_log_bounds(F(n-base, n+base), terms)
    lo = (1+k*log2[0]+lo)*scale/n
    hi = (1+k*log2[1]+hi)*scale/n
    return lo.__floor__(), hi.__ceil__()


def bracket_string(x, digits, upper):
    y = x*10**digits
    a = y.__ceil__() if upper else y.__floor__()
    return f"{a//10**digits}.{a%10**digits:0{digits}d}"


def h1():
    # Prefix length is even. Delta^j f(N) nonnegative and decreasing up to
    # order M because 1+log(2N+1)>H_(M+1); see HANKEL_RU.md.
    N, M, terms, scale = 64, 60, 36, 10**35
    require(N % 2 == 0 and M+1 < 2*N+1, "Euler remainder premise")
    log2 = atanh_log_bounds(F(1, 3), terms)
    weights = [F((-1)**i) for i in range(N)]
    weights += [(-1)**i*sum((F(comb(j, i), 2**(j+1)) for j in range(i, M)), F(0))
                for i in range(M)]
    lo, hi = F(0), F(0)
    for n, w in enumerate(weights):
        a, b = scalar_bounds(2*n+1, log2, terms, scale)
        lo += w*F((a if w >= 0 else b), scale)
        hi += w*F((b if w >= 0 else a), scale)
    hi += F(1, 2**M)
    require(0 < hi-lo < F(1, 10**18), "H1 interval width")
    require(F(592496846600, 10**12) < lo <= hi < F(592496846601, 10**12),
            "H1 corrected decimal")
    # Independent, deliberately crude direct integral of u exp(-u) on S=1.
    K = 4096
    g = lambda n: (1+log(n))/n
    area = fsum(g(4*k+1)-g(4*k+3) for k in range(K))
    require(area < float(lo) <= float(hi) < area+g(4*K+1), "direct integral")
    require(hi < F(592496846609, 10**12)-F(1, 2*10**12), "H1 handover decimal accepted")
    return {"interval": [bracket_string(lo, 18, False), bracket_string(hi, 18, True)],
            "prefix": N, "euler_order": M, "log_terms": terms, "scale": scale,
            "direct_integral_blocks": K, "handover_rounding_rejected": True}


def h2():
    moment = sum(c*factorial(j) for j, c in [(2, 1), (3, 2), (4, 1)])
    require(moment == 38 and factorial(2) == 2, "H2 moments")
    # With a=exp(-3), signed mass is (1-a)^2+2a-(1+a^2); variation adds.
    checks = 0
    for a in (F(1, 13), F(1, 20), F(1, 42)):
        regular, edges, middle = (1-a)**2, 2*a, -(1+a*a)
        require(regular+edges+middle == 0, "C'' signed mass")
        require(regular+edges-middle == 2*(1+a*a), "C'' variation")
        require(regular-edges+middle != 0, "H2 edge-sign mutation")
        checks += 1
    # Nonconstant exponential tests of the distributional identity. Put
    # x=exp(-1); after integrating each branch every term is rational in x.
    # Checking other rational x also catches the wrong shift/mass convention.
    exp_tests = 0
    for x in (F(1, 3), F(2, 5), F(1, 2)):
        a = x**3
        for z in (1, 2):
            transform = (1-x**(3+z))*(1-x**(3-z))/(9-z*z)
            translated = a*(x**z+x**(-z))
            require(z*z*transform == 9*transform+translated-1-a*a,
                    "H2 nonconstant distribution test")
            require(z*z*transform != 9*transform-translated-1-a*a,
                    "H2 nonconstant false atom sign")
            exp_tests += 1
    # D on exp(-u)*P equals exp(-u)*[-uP''+(2u-1)P'+P].
    laguerre_eigen = 0
    for n in range(13):
        p = [F(comb(n, j)*(-2)**j, factorial(j)) for j in range(n+1)]+[F(0)]
        require(all((2*j+1)*p[j]-(j+1)**2*p[j+1] == (2*n+1)*p[j]
                    for j in range(n+1)), "scaled Laguerre eigenvalue")
        laguerre_eigen += 1
    require(F(25, 4)**2 > 38 and F(3, 2)**2 > 2, "H2 square roots")
    require(1+1+F(1, 2) > 2 and 2**6 == 64, "H2 exponential comparison")
    q = (2*(1+F(1, 64))+F(1, 9))*F(25, 4)+F(1, 2)
    require(q < 14 and q*q/2 < 98 < 100, "H2 strict budget")
    return {"weighted_moment": moment, "TV_samples": checks, "exponential_tests": exp_tests,
            "laguerre_eigenpolynomials": laguerre_eigen,
            "norm_upper": str(q), "weighted_energy_upper": str(q*q/2),
            "reversed_edge_sign_rejected": checks}


def h3():
    valid = bad = trace = 0
    for N in range(9):
        for J in range(8):
            for pattern in range(4):
                a = [F((i+1)**2-(2+pattern)*(i % 3), i+3) for i in range(N+J+1)]
                d = [F(((-1)**(i+pattern))*(2*i+pattern+1), i+2) for i in range(N+1)]
                # Multiply polynomials in ascending monomial coordinates (not
                # by the defining Hankel row formula), retain all needed degrees.
                product = [F(0)]*(len(a)+len(d)-1)
                for i, x in enumerate(a):
                    for t, y in enumerate(d):
                        product[i+t] += x*y
                head = [sum(a[k]*d[n-k] for k in range(n+1)) for n in range(N+1)]
                rows = [sum(a[j+k+1]*d[N-k] for k in range(N+1)) for j in range(J)]
                require(product[:N+1+J] == head+rows, "H3 coefficients")
                require(sum(x*x for x in product[:N+1+J]) ==
                        sum(x*x for x in head)+sum(x*x for x in rows), "H3 energy")
                wrong = [sum(a[j+k+1]*d[k] for k in range(N+1)) for j in range(J)]
                valid += 1
                bad += (wrong != rows)
        b = [F(m+1, m+3) for m in range(N+1)]
        sq = sum(b[j+k+1]**2 for j in range(N) for k in range(N-j))
        require(sq == sum(n*b[n]**2 for n in range(1, N+1)), "Hankel HS triangle")
        trace += 1
    require(bad > 0, "H3 unreversed-vector control")
    return {"products": valid, "trace_triangles": trace, "unreversed_rejected": bad}


# A Gaussian rational is an ordered pair. Separate arithmetic makes every mode
# and convolution comparison exact, including nonreal modes and negative indices.
def add(x, y):
    return (x[0]+y[0], x[1]+y[1])


def scale(k, x):
    return (k*x[0], k*x[1])


def mul(x, y):
    return (x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0])


def normsq(x):
    return x[0]**2+x[1]**2


def inv(x):
    a = normsq(x)
    return (x[0]/a, -x[1]/a)


ONE, ZERO = (F(1), F(0)), (F(0), F(0))


def power(x, n):
    if n < 0:
        return power(inv(x), -n)
    y = ONE
    while n:
        if n & 1:
            y = mul(y, x)
        x, n = mul(x, x), n//2
    return y


def difference(s, middle=2):
    indices = [j for j in s if j-1 in s and j+1 in s]
    return {j: scale(F(1, 4), add(scale(middle, s[j]), scale(-1, add(s[j-1], s[j+1]))))
            for j in indices}


def h4():
    H, N, max_m = 2, 12, 4
    modes = [(F(0), F(3, 4)), (F(1, 2), F(13, 4)), (F(-1, 3), F(9, 4))]
    checked = mutated = 0
    for z in modes:
        r = mul(add(ONE, z), inv(add(z, scale(-1, ONE))))
        denom = add(ONE, scale(-1, mul(z, z)))
        lam = inv(denom)
        amplitude = mul((F(3, 5), F(-2, 7)), add(r, scale(-1, ONE)))
        seq = {i: mul(amplitude, power(r, i)) for i in range(-N, N+1)}
        if z[0] == 0:
            require(normsq(denom) == (1+z[1]**2)**2 > 1, "H4 low critical")
        else:
            require(abs(z[1]) > H and normsq(denom) >= H**4 and
                    normsq(r) <= 1+F(2, H**2), "H4 high-mode bounds")
        wrong = difference(seq, middle=3)
        for m in range(max_m+1):
            reference = {i: mul(mul(amplitude, power(lam, m)), power(r, i)) for i in seq}
            require(reference == seq, "H4 finite mode")
            if m == 1:
                mutated += sum(wrong[i] != x for i, x in reference.items())
            checked += len(seq)
            seq = difference(seq)
    # With finite support the *whole* zero-extended output is retained here.
    seq = {i: (F((i*i+3*i) % 11-4, 7), F(i, 9)) for i in range(-5, 6)}
    for _ in range(8):
        old = sum(map(normsq, seq.values()))
        extended = {i: seq.get(i, ZERO) for i in range(min(seq)-2, max(seq)+3)}
        seq = difference(extended)
        require(sum(map(normsq, seq.values())) < old, "H4 finite-energy contraction")
    require(mutated > 0, "H4 wrong central coefficient control")
    return {"mode_indices": checked, "bad_multiplier_rejected": mutated,
            "full_support_contractions": 8, "H_model": H, "N": N, "max_m": max_m}


def no_go():
    a, b = F(5, 6), F(7, 8)
    def poly(r):
        return sum((-r)**j for j in [0, 1, 2, 3, 4, 5, 7])
    for r in (a, b, F(6, 7)):
        require((1+r)*poly(r) == 1-r**6-r**7-r**8, "model factor")
        require(-6*r**5-7*r**6-8*r**7 < 0, "model slope")
    require(poly(a) > 0 > poly(b) and 3*a**6 > 1 > 3*b**12, "model root strip")
    require(poly(b)+b**7 > 0, "omitting last interval should lose the root bracket")
    return {"P_at_minus_5_6": str(poly(a)), "P_at_minus_7_8": str(poly(b)),
            "3a6_minus_1": str(3*a**6-1), "1_minus_3b12": str(1-3*b**12),
            "missing_interval_rejected": True}


if __name__ == "__main__":
    print(json.dumps({"status": "PASSED", "H1": h1(), "H2": h2(), "H3": h3(), "H4": h4(),
                      "model": no_go(), "scope": "finite checks; H1 decimal rigorously enclosed"},
                     ensure_ascii=True, indent=2, sort_keys=True))
