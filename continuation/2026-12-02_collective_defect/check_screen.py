"""Exact tests of the nonlinear screen, two defect species, and physical pulse."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def fac(n):
    f = {}
    k = 2
    while k * k <= n:
        while n % k == 0:
            f[k] = f.get(k, 0) + 1
            n //= k
        k += 1
    if n > 1:
        f[n] = 1
    return f


def mu(n):
    f = fac(n)
    return 0 if any(v > 1 for v in f.values()) else (-1) ** len(f)


def clean(c):
    return {k: v for k, v in c.items() if v}


X, LIMIT = 9000, 27_000_000  # log(X)<10, e<3: dominates full physical cutoff.
one, both = (3373, 3389), (3373, 3371)
assert all(fac(p) == {p: 1} for p in set(one + both))
assert 3 * min(one + both) ** 2 > LIMIT
assert all(X < 3 * p and 4 * 3 * p < 5 * X for p in set(one + both))
# Thus 0 < log(3p/X) < 1/4. For n=q=1 the true front tests are positive.


def oracle(S):
    def theta(a):
        return -1 if a % 3 == 0 and any(a % p == 0 for p in S) else 1

    assert theta(3) == theta(S[0]) == 1 and theta(3 * S[0]) == -1
    atoms = {}   # every possible change <= LIMIT; evaluate ORIGINAL h_s - h_0
    for p in S:
        for a in range(3 * p, LIMIT + 1, 3 * p):
            v = mu(a) ** 2 * chi(a) * (theta(a) - 1)
            if v:
                atoms[a] = v
    direct, physical, branched = Counter(), Counter(), Counter()
    labels = {3 * p: p for p in S}
    for a, v in atoms.items():
        # For a=3p keep the exact formal factor alpha(log(3p/X));
        # every other nonzero changed atom has a >= 15p and alpha=1.
        label = labels.get(a, 0)
        for n in range(1, LIMIT // a + 1, 2):
            direct[a * n] += v * mu(n) * chi(n)
            physical[a * n, label] += v * chi(n)
            if a % 5:  # a genuine new cofactor test; the anchors 3p survive
                branched[a * n] += v * mu(n) * chi(n)

    species, pulse = Counter(), Counter()
    for p in S:
        for j in (3, 9):
            for r in range(1, isqrt(LIMIT // (j * p)) + 1):
                if gcd(r, 6 * p) == 1:
                    species[j * p * r * r] = 2 * chi(p) * mu(r)
        # Fixed G has chi(k) times the number of squarefree divisors coprime to 6.
        for k in range(1, LIMIT // (3 * p) + 1, 2):
            count = 2 ** len([r for r in fac(k) if r != 3])
            pulse[3 * p * k, p] += 2 * chi(p) * chi(k)
            pulse[3 * p * k, 0] += 2 * chi(p) * chi(k) * (count - 1)
    assert clean(direct) == clean(species)
    assert clean(physical) == clean(pulse)
    assert all(isqrt(m) ** 2 != m and m > X for m in clean(direct))
    assert direct[3 * S[0]] == direct[9 * S[0]] == 2
    assert direct[3 * S[0] * 25] == direct[9 * S[0] * 25] == -2
    fake = dict(clean(species))
    del fake[9 * S[0]]
    assert fake != clean(direct)  # omitting the shared small-prime state fails
    # If 3 is removed from the gate, the newly changed coefficient at p is -2chi(p).
    assert direct[S[0]] == 0 != -2 * chi(S[0])
    groups = 0
    for p in S:
        for j in (3, 9):
            for r in range(1, isqrt(LIMIT // (j * p)) + 1):
                if not mu(r) or gcd(r, 6 * p) != 1:
                    continue
                # Strip chi(rs) BEFORE summing the completed radical block.
                value = sum(chi(r * s) * branched[j * p * r * s]
                            for s in range(1, r + 1) if r % s == 0)
                assert value == 2 * chi(p) * mu(r)
                groups += 1
    for p in S:
        assert direct[15 * p] == branched[75 * p] == 0
        assert abs(branched[15 * p]) == abs(direct[75 * p]) == 2
    return len(clean(direct)), len(clean(physical)), groups


if __name__ == "__main__":
    for screen in (one, both):
        n_c, n_p, groups = oracle(screen)
        print(f"S={screen}: c(r) and pulse match direct coefficients through {LIMIT}; "
              f"{n_c} nonzero defect terms, {n_p} nonzero formal impulse terms; "
              f"{groups} completed radical checks after branching at 5.")
    assert [chi(p) for p in one] == [1, 1]
    assert [chi(p) for p in both] == [1, -1]
    # |p^-1/2-q^-1/2|/(p^-1/2+q^-1/2)=|p-q|/(sqrt(p)+sqrt(q))^2
    margin = Fraction(abs(both[0] - both[1]), 4 * min(both))
    assert margin < Fraction(1, 6000)
    print(f"Real arithmetic null twin: equal-count opposite residues have "
          f"|W_chi|/W < {margin} < 1/6000; same residues give exactly 1.")
