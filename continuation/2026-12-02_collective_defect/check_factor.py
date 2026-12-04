"""Exact signed left-edge telescoping; Arb certificate at the true box length."""
from collections import Counter
from math import isqrt
from flint import arb, ctx


def m4(n):
    if n % 2 == 0:
        return 0
    rem = n
    value = 1 if n % 4 == 1 else -1
    for p in range(3, isqrt(n) + 1, 2):
        if rem % p == 0:
            value = -value
            rem //= p
            if rem % p == 0:
                return 0
    return -value if rem > 1 else value


def floor_cert(x):
    n = int(float(x))
    assert x > n and x < n + 1
    return n


def clean(c):
    return {k: v for k, v in c.items() if v}


def main():
    ctx.prec = 150
    j = 3 / (2 * arb.pi() ** 2)
    d0 = arb(100).log()
    assert m4(101) == -1 and m4(99) == 0 and m4(105) == -1
    tests = 0
    for hi in (105, 112, 127, 144, 195, 256):
        # Real data at all active atoms; coefficient at n represents M(n)/sqrt(n).
        end = arb(hi) + arb(1) / 3
        s = end.log()
        l = s - j
        left = floor_cert(l.exp())
        F = lambda n: {a: m4(a) for a in range(101, n + 1) if m4(a)}
        direct = F(hi)
        recon = Counter()
        k = 0
        while s - k * j > d0:
            lo = floor_cert((s - (k + 1) * j).exp())
            top = floor_cert((s - k * j).exp())
            for a in range(max(100, lo) + 1, top + 1):
                recon[a] += m4(a)
            k += 1
        assert clean(recon) == direct
        if left < 100:
            assert any(m4(n) for n in range(left + 1, 101))
            tests += 1
        # Direct commutator vs Stieltjes partial summation; alpha values at
        # separate evaluation points are formal independent labels, not floats.
        jumps = [n for n in direct if n > left]
        lhs, rhs = Counter(), Counter()
        for n in jumps:
            lhs[n, n] += m4(n)
            lhs[n, "right"] -= m4(n)
        active = F(left)
        for n, v in active.items():
            rhs[n, "right"] += v
            rhs[n, "left"] -= v
        prev = "left"
        for point in jumps + ["right"]:
            for n, v in active.items():
                rhs[n, point] -= v
                rhs[n, prev] += v
            if point != "right":
                active[point] = m4(point)
            prev = point
        assert clean(lhs) == clean(rhs)
    assert tests >= 2
    # A null twin from the arithmetic-grid sinusoid in BF4. Here psi=1
    # throughout these windows. The full period sum is tiny, the pinned
    # initial eighth-period sum positive. All endpoints certified, as are cos sums.
    w = 2 * arb.pi() / j
    d = 72 * j
    N = floor_cert(d.exp())
    def total(x, y):
        return sum(((w * arb(n).log()).cos() / n
                    for n in range(floor_cert(x.exp()) + 1,
                                   floor_cert(y.exp()) + 1)), arb(0))
    full = total(d, d + j)
    anchor = total(d, d + j / 8)
    assert N > 40_000 and abs(full) < arb(1) / 1000 and anchor > arb(1)/100
    print(f"{len((105,112,127,144,195,256))} signed telescopes and formal "
          f"commutators agree on actual M(n); clipping changes {tests} edge windows.")
    print(f"j = 3/(2*pi^2), d=72*j, floor(exp(d))={N}: "
          f"full-period absolute mass < 1/1000; pinned eighth-period mass > 1/100.")


if __name__ == "__main__":
    main()
