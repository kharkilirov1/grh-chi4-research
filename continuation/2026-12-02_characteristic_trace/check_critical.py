"""Interval sign witness on the actual critical line and exact jet-algebra controls."""
from fractions import Fraction
from math import factorial
from flint import acb, arb, ctx, dirichlet_char


def critical():
    ctx.prec = 160
    ch = dirichlet_char(4, 3)
    assert [ch(i).real.unique_fmpz() for i in range(1, 5)] == [1, 0, -1, 0]
    for t, lo, hi in ((6, "0.000970", "0.000972"), (7, "-0.0223", "-0.0222")):
        s = acb(arb(1)/2, t)
        v = (s+1)/2
        common = (4/acb.pi())**v * v.gamma()
        direct = common * s.dirichlet_l(ch)
        blocks = common * acb(4)**(-s) * (s.zeta(acb(1)/4) - s.zeta(acb(3)/4))
        assert direct.overlaps(blocks)
        for q in direct, blocks:
            assert arb(lo) < q.real and q.real < arb(hi)
            assert q.imag.contains(0)
        print(f"height={t} completed beta={direct} (Hurwitz agrees)")
    lower = Fraction(9, 100)*Fraction(2, 5)*Fraction(23, 72)/(2*7*31)
    assert lower == Fraction(23, 868000) and lower > Fraction(1, 40000)
    print("simple-zero uniform mass lower constant:", lower)


def jets():
    # Treat prime logarithms as independent additive formal weights, not rounded logs.
    # This substitution tests the polynomial identities exactly, not the analytic theorem.
    N, order = 315, 4
    mu = [0]*(N+1)
    mu[1] = 1
    for a in range(2, N+1):
        mu[a] = -sum(mu[j] for j in range(1, a) if a % j == 0)
    failed_flip = 0
    for n in range(1, N+1, 2):
        ps = [p for p in range(2, n+1) if n % p == 0 and
              all(p % k for k in range(2, p))]
        ds = [a for a in range(1, n+1) if n % a == 0]
        ch = lambda d: (0, 1, 0, -1)[d%4]
        def coeff(k, flip):
            return sum(mu[a] * ch(a) * ch(n//a) * (-1 if flip and a==3 else 1)
                       * sum(p for p in ps if a%p == 0)**k for a in ds)
        prod = [Fraction(1)] + [Fraction(0)]*order
        for p in ps:
            local = [0]+[-Fraction(p**k, factorial(k)) for k in range(1, order+1)]
            prod = [sum(prod[j]*local[k-j] for j in range(k+1)) for k in range(order+1)]
        for k in range(order+1):
            assert coeff(k, False) == ch(n)*factorial(k)*prod[k]
        if coeff(0, True) != coeff(0, False):
            failed_flip += 1
            assert n%3 == 0
        assert coeff(1, False) == (-ch(n)*ps[0] if len(ps)==1 else 0)
    assert failed_flip == len(range(3, N+1, 6))
    print(f"odd n <= {N}: jets 0..{order} exact; sign flip M(3) changes {failed_flip} outputs")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    critical()
    jets()
