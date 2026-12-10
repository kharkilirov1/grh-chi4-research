"""Integer verification of layer inversion after an exponential tilt of the inputs."""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, isqrt, prod


def subset_dp(primes, degree, ground, kernel, tilt):
    polys = [Counter() for _ in range(degree + 1)]
    polys[0][0] = 1
    for p in primes:
        n = (p*p-ground)//24
        w = kernel(p) * (tilt ** n)
        for j in range(degree,0,-1):
            for k, coefficient in polys[j-1].items():
                polys[j][k+n] += w * coefficient
    return polys[degree]


def main():
    primes = (37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107)
    degree, ground = 4, primes[0]**2
    chi = lambda n: 1 if n % 4 == 1 else -1
    raw = defaultdict(Counter)
    for a in combinations(primes,degree):
        s=sum(p*p for p in a)
        raw[s][prod(a)%576] += 1
    for w in (1,2,3):
        for name, k in [('principal',lambda n:1), ('chi4',chi)]:
            tilted = subset_dp(primes,degree,ground,k,w)
            assert len(tilted) == len(raw)
            for s, counts in raw.items():
                assert (s-degree*ground) % 24 == 0
                z=(s-degree*ground)//24
                assert sum(k(r)*n for r,n in counts.items()) * w**z == tilted[z]
    mod4_energy = unsigned = signed = 0
    for s, counts in raw.items():
        plus = sum(v for r,v in counts.items() if chi(r)==1)
        minus = sum(counts.values())-plus
        unsigned += (plus+minus)**2
        signed += (plus-minus)**2
        mod4_energy += plus**2 + minus**2
        assert all((r*r-1-s+degree)%576 == 0 for r in counts)
    assert 2*mod4_energy == unsigned + signed
    assert 47**2+103**2 == 37**2+107**2 == 12818
    assert chi(47*103) == -chi(37*107)
    # Exact edge obstruction with b=2/5, H=R^(4/5), m=R^(1/10).
    R, H, W, m = 2**20, 2**16, 128, 4
    target = m*R**2 + 2*m*R*W + R
    target += (m-target) % 24
    delta = target-m*R**2
    limit = delta//(2*R)
    remainder = delta % (2*R)
    assert target % 24 == m and limit**2 < remainder
    candidates = [n for n in range(R+1, R+min(H,limit)+1)
                  if all(n%d for d in range(2,isqrt(n)+1))]
    assert len(candidates)>m
    assert not any(sum(p*p for p in subset)==target for subset in combinations(candidates,m))
    print('empty admissible layer: R, H, m, s, maximal sum of offsets, residue mod 2R:')
    print(R,H,m,target,limit,remainder)
    print('candidate primes and subsets directly exhausted:',len(candidates),comb(len(candidates),m))
    print('exact tilted identities for two characters, three weights, layers:',len(raw))
    print('unsigned energy, chi4 energy, product mod4 refinement:',unsigned,signed,mod4_energy)
    print('opposite chi4 signs at s=12818, with two primes per subset: PASS')


if __name__ == '__main__':
    main()
