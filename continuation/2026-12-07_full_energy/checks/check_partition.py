"""Exact checks of the minimax identity and of the exhaustive prime-sector maps."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import factorial, prod


@cache
def compositions(total, length):
    if length == 1:
        return [(total,)]
    return [(head,) + tail for head in range(total + 1)
            for tail in compositions(total - head, length - 1)]


def a(n):
    return F(n**n, factorial(n))


def balanced_formula(m, j):
    vals = []
    for s in range(j + 1):
        q, r = divmod(m + s,j)
        vals.append(a(q)**(j-r) * a(q+1)**r / (m+s)**m)
    return min(vals)


def mode_at_masses(masses,m,occups):
    # Multiply the monomial by m! * sum(masses)^m to compare integers.
    return max(weight * prod(n**k for n,k in zip(masses,t))
               for t,weight in occups)


def check_minimax():
    vertices = cases = 0
    for m in range(1,8):
        for j in range(1,6):
            occups = [(t,factorial(m)//prod(factorial(k) for k in t))
                      for t in compositions(m,j)]
            # Exhaust all ordered probability vectors at the candidate vertex denominators;
            # this also checks many points that are not vertices.
            by_denominator = []
            for total in range(m,m+j+1):
                least = None
                for masses in compositions(total,j):
                    val = mode_at_masses(masses,m,occups)
                    least=val if least is None else min(least,val)
                    vertices += 1
                by_denominator.append(F(least,factorial(m)*total**m))
            h = balanced_formula(m,j)
            assert h == min(by_denominator)
            if 3*j >= 5*m:  # A rational subset of j >= m/log(2).
                assert h == F(1,j**m)
            cases += 1
    return cases,vertices


def direct_signed_fields():
    primes=[5,7,11,13,17,19,23,29,31,37,41]
    degree=3
    terms=[]
    global_layers=Counter()
    collisions=Counter()
    for choice in combinations(range(len(primes)),degree):
        mask=sum(1<<i for i in choice)
        exponent=sum(primes[i]**2 for i in choice)
        sign=prod(1 if primes[i]%4==1 else -1 for i in choice)
        global_layers[exponent]+=sign
        collisions[exponent]+=1
        terms.append((mask,exponent,sign))
    assert max(collisions.values())>1
    assert sum(abs(v) for v in global_layers.values())<len(terms)
    signed_total=sum(v*v for v in global_layers.values())
    peak_mixed=peak_pure=None
    for color in range(1<<(len(primes)-1)):
        # Exhaust partitions up to exchanging color names, allowing an empty color.
        sectors=[Counter() for _ in range(degree+1)]
        for mask,exponent,sign in terms:
            sectors[(mask&color).bit_count()][exponent]+=sign
        joined=Counter()
        for sector in sectors:
            joined.update(sector)
        assert joined==global_layers
        energies=[sum(v*v for v in sector.values()) for sector in sectors]
        gram=[[sum(v*other.get(s,0) for s,v in sector.items())
               for other in sectors] for sector in sectors]
        assert sum(map(sum,gram))==signed_total
        assert energies==[gram[i][i] for i in range(degree+1)]
        mix=max(energies)
        pure=max(energies[0],energies[-1])
        peak_mixed=mix if peak_mixed is None else min(peak_mixed,mix)
        peak_pure=pure if peak_pure is None else min(peak_pure,pure)
    return signed_total,peak_mixed,peak_pure,1<<(len(primes)-1)


if __name__=='__main__':
    cases,vertices=check_minimax()
    print("Transition formula agrees with all degree/color cases:",cases)
    print("Ordered probability vectors checked by direct enumeration:",vertices)
    print("h(2,2), h(4,4), h(6,6):",
          *(str(balanced_formula(m,m)) for m in (2,4,6)))
    q,mix,pure,n=direct_signed_fields()
    print("Exact prime colorings checked (modulo label swap):",n)
    print("Signed total Q; smallest maximum energy of exhaustive mixed sectors; pure:",q,mix,pure)
