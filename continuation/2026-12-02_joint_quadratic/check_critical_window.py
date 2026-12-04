"""Exact finite controls for cardinality tilt and a moving cutoff.

No floating point. Only the Bernoulli oracle substitutes rational local weights
for 1/sqrt(p). The physical finite model uses genuine M, chi and stores the
factor 1/sqrt(N) symbolically; it uses rational compact test profiles, not K,g.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, prod

MAIN = (107,109,179,181)
RESERVE = (3,5,7)


def subsets(ps):
    return [s for k in range(len(ps)+1) for s in combinations(ps,k)]


def tilt():
    ps = MAIN
    # Positive rational local weights in CL3/CL4, allowing exact probabilities.
    r = {p: Q(1, isqrt(p)+1) for p in ps}
    assert not set(ps).intersection(RESERVE)
    sets = subsets(ps)
    event = [s for s in sets if 1 <= len(s) <= 2 and 109 in s]
    base = sum(prod(r[p] for p in s) for s in event)
    l = {p: j+2 for j,p in enumerate(ps)}   # finite additive-score oracle
    means = []
    for z in (Q(1,2),Q(3,2),Q(5,2)):
        w = {p: z*r[p]/(1+z*r[p]) for p in ps}
        Z = prod(1+z*r[p] for p in ps)
        prob = {s: prod(w[p] if p in s else 1-w[p] for p in ps) for s in sets}
        assert sum(prob.values()) == 1
        for s in sets:
            assert Z*prob[s] == z**len(s)*prod(r[p] for p in s)
        assert Z*sum(prob[s]*z**(-len(s)) for s in event) == base
        # Wrong compensation keeps the opposite tilt, including both |S| layers.
        assert Z*sum(prob[s]*z**len(s) for s in event) != base
        for p in ps:
            assert sum(prob[s] for s in sets if p in s) == w[p]
            for q in ps:
                if p != q:
                    assert sum(prob[s] for s in sets if p in s and q in s) == w[p]*w[q]
        means.append(sum(prob[s]*sum(l[p] for p in s) for s in sets))
        assert means[-1] == sum(w[p]*l[p] for p in ps)
        assert sum(prob[s]*(sum(l[p] for p in s)-means[-1])**2 for s in sets
                   ) == sum(w[p]*(1-w[p])*l[p]**2 for p in ps)
    assert means[0] < means[1] < means[2]
    print("PASS 3 exact cardinality tilts: event reweighting, both signs of log z,"
          " marginals, covariances, score mean/variance; wrong exponent rejected.")


def chi(a):
    return (0,1,0,-1)[a%4]


def mu(n):
    p, s = 2, 1
    while p*p <= n:
        if n%p == 0:
            n //= p
            s = -s
            if n%p == 0:
                return 0
        p += 1
    return -s if n>1 else s


def vecsum(a,b,sgn=1):
    c = Counter(a)
    for n,v in b.items():
        c[n] += sgn*v
    return {n:v for n,v in c.items() if v}


def mul(a,b):
    c = Counter()
    for n,v in a.items():
        for m,w in b.items():
            c[n*m] += v*w
    return {n:v for n,v in c.items() if v}


def windows():
    Y, scale, d0scale = 181, 400, 100
    primes = [p for p in range(3,Y+1,2)
              if all(p%d for d in range(2,isqrt(p)+1))]
    assert set(MAIN+RESERVE) <= set(primes)
    P = prod(primes)
    # 4/3 > exp(1/4), 11/8 < exp(3/8): these bins are strictly nested.
    tags = {p*q for p in MAIN for q in RESERVE
            if Q(4,3)*scale <= p*q <= Q(11,8)*scale}
    assert tags == {535,537,543,545} and {chi(b) for b in tags} == {-1,1}
    sensors = [Q(5,8),Q(2,3)]   # exp(u), with u in the true bulk I

    # e<3 and exp(u)<1 imply aq<=3*scale whenever the true kernel can
    # contribute. Check ALL candidates for these tags, not just the seeds.
    candidates = [(a,q) for a in range(1,3*scale+1,2)
                  if mu(a) and gcd(a,P) in tags
                  for q in range(1, 3*scale//a+1,2)]
    assert set(candidates) == {(b,1) for b in tags}

    def parts(cutoff, observation, sensor):
        plus, minus, contrast = {}, {}, {}
        for a,q in candidates:
            b = gcd(a,P)
            # Rational monotone cutoff and compact K-test in exp coordinates.
            alpha = min(Q(1),max(Q(0),Q(a,cutoff)-1))
            r = observation*sensor/(a*q)
            kernel = max(Q(0),r-Q(2,5)) if r<=1 else Q(0)
            v = alpha*kernel
            if not v:
                continue
            c = mu(a)*chi(a)*chi(q)*v
            side = plus if mu(a) == chi(b) else minus   # theta(b)=chi(b)
            side[a*q] = c
            contrast[a*q] = chi(b)*chi(a)*chi(q)*v
        return plus,minus,contrast

    cross_totals = []
    for c in [scale,d0scale]:
        accum = {}
        for sensor in sensors:
            pos,neg,D = parts(c,scale,sensor)
            assert set(pos)|set(neg) == tags and set(pos).isdisjoint(neg)
            assert min(pos.values())>0 and max(neg.values())<0
            assert vecsum(pos,neg,-1) == D and min(D.values())>0
            j = vecsum(pos,neg)
            assert vecsum(mul(j,j),mul(D,D),-1) == {
                n:4*v for n,v in mul(pos,neg).items()}
            accum = vecsum(accum,mul(pos,neg))
        assert accum and max(accum.values()) < 0
        cross_totals.append(accum)
    # Earlier d0 changes the cutoff, not t=s+u: magnitudes grow, same
    # isolated sources and signs. A false move of the sensors loses all rows.
    assert cross_totals[0].keys() == cross_totals[1].keys()
    assert all(cross_totals[1][n]<v for n,v in cross_totals[0].items())
    assert all(parts(d0scale,d0scale,sensor)==({},{},{}) for sensor in sensors)
    print(f"PASS true labels {sorted(tags)}, only (a,q)=(b,1) at both cutoffs;"
          f" 2 fixed sensors, {len(cross_totals[0])} strictly negative formal"
          " mixed coefficients, polarization exact; false moving sensors vanish.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    tilt()
    windows()
