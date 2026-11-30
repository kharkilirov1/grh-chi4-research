"""Exact finite controls for the triangular bound.  Not an asymptotic or GRH test.

True mu*chi signs and 1/sqrt(m n) are retained. A finite autocorrelation and a
rational increasing profile replace the analytic kernel and cutoff. Radicals
are stored by squarefree representatives, with rational coefficients.
"""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import gcd
import json


def addterm(bag, d, value):
    val = bag.get(d, 0) + value
    if val:
        bag[d] = val
    else:
        bag.pop(d, None)


def axpy(bag, t, vec):
    for d, q in vec.items():
        addterm(bag, d, t*q)


def sign_chi(n):
    return 1 if n % 4 == 1 else -1


def square_into(bag, terms, scale):
    # sqrt(ab)=(a,b)*sqrt(ab/(a,b)^2) for squarefree a,b.
    for a, x in terms.items():
        for b, y in terms.items():
            g = gcd(a, b)
            addterm(bag, a*b//(g*g), scale*x*y*g)


def digest(v):
    payload = repr(sorted((d, int(q.numerator), int(q.denominator))
                          for d, q in v.items())).encode("ascii")
    return sha256(payload).hexdigest()[:16]


def check(with_primes):
    # A finite admissible marking can be empty; these are sample unmarked primes.
    primes = (5, 7, 11, 13, 17, 19)
    divisors = {p*q: (1,p,q,p*q) for p,q in combinations(primes, 2)}
    if with_primes:
        divisors.update({p: (1,p) for p in primes})
    support = sorted(divisors)
    mob = {1: 1, **{p: -1 for p in primes},
           **{p*q: 1 for p, q in combinations(primes, 2)}}
    M = {n: sign_chi(n)*mob[n] for n in support}
    # End profiles 0 and 1 included, and the covariance really has negative lags.
    u = {n: max(F(0), min(F(1), F(i-1, len(support)-3)))
         for i,n in enumerate(support)}
    shifts = {n: i//3 for i,n in enumerate(support)}
    impulse = (3, -5, 2, 3)
    H = {n: {shifts[n]+j: v for j,v in enumerate(impulse)} for n in support}

    def conv(a,b):
        return sum(z*H[b].get(t, 0) for t,z in H[a].items())

    def pair_into(bag, m, n, fac):
        g = gcd(m,n)
        d = m*n//(g*g)
        addterm(bag, d, F(M[m]*M[n],g*d)*fac)

    up, down, sym = {}, {}, {}
    good = bad = neg = nonzero_off = 0
    for m in support:
        for n in support:
            K = min(u[m],u[n]) - u[m]*u[n]
            assert u[m]*(1-u[n]) == K + max(F(0),u[m]-u[n])
            if gcd(m,n) > 1:
                bad += 1
                continue
            assert m != n
            good += 1
            C = conv(m,n)
            neg += int(C < 0)
            nonzero_off += int(C != 0 and K != 0)
            pair_into(sym,m,n,-C*K/3)
            pair_into(up if m<n else down, m,n, -C*u[m]*(1-u[n])/3)
    assert good and bad and neg and nonzero_off
    halfsym = {}
    axpy(halfsym,F(1,2),sym)
    assert up == halfsym and up

    cuts = sorted({F(0), F(1), *u.values()})

    def grams(centered=True):
        norms = {h:{} for h in mob}
        for left,right in zip(cuts,cuts[1:]):
            dz = right-left
            z = (left+right)/2
            for h, Q in norms.items():
                slices = {}
                for n in support:
                    if h not in divisors[n]:
                        continue
                    f = int(z <= u[n]) - (u[n] if centered else 0)
                    for t,H_t in H[n].items():
                        addterm(slices.setdefault(t,{}),n,F(M[n],n)*f*H_t)
                for v in slices.values():
                    square_into(Q,v,dz)
        return norms

    def reconstruct(norms, signs):
        v = {}
        for h,g in norms.items():
            axpy(v,-F(signs(h),6),g)
        return v

    Q = grams()
    # Check individual norms, not only their coprime combination: a wrong
    # sqrt(m*n) at a shared prime can disappear in inclusion-exclusion.
    oracle = {h:{} for h in mob}
    for m in support:
        for n in support:
            K = min(u[m],u[n])-u[m]*u[n]
            for h in set(divisors[m]).intersection(divisors[n]):
                pair_into(oracle[h],m,n,K*conv(m,n))
    assert oracle == Q
    via_gram = reconstruct(Q,mob.__getitem__)
    assert up == via_gram
    mutants = [
        reconstruct(Q,lambda h: int(h==1)),       # erase gcd sieve
        reconstruct(Q,lambda h: 1),               # signs of collision terms lost
        reconstruct(grams(False),mob.__getitem__),  # uncentered indicator
        sym,                                      # omit oriented factor 1/2
        down,                                     # wrong oriented triangle
    ]
    assert all(v != up for v in mutants)
    corrections = sum(bool(g) for h,g in Q.items() if h>1)
    assert corrections
    return {"primes_included": with_primes, "rows":len(support),
            "exact_coprime_ordered_pairs":good, "excluded_not_coprime":bad,
            "negative_correlation_entries":neg, "nonzero_off_diagonal":nonzero_off,
            "active_nontrivial_h":corrections, "distinct_radicals":len(up),
            "mutants_rejected":len(mutants), "exact_sum_digest":digest(up)}


if __name__ == "__main__":
    for with_primes in (False,True):
        print(json.dumps(check(with_primes),sort_keys=True))
    print("PASS: two radical identities, center/sign/orientation controls; finite scope only")
