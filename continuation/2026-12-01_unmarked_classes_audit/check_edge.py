"""Exact finite witnesses for the edge audit. Only standard Python.
Frozen positive witnesses: both rank/density symmetries, all divisor identities, four
thresholds on the 105 odd squarefree inputs to 256, and Gram jet cardinality.
Negative controls: omit the 9-layer, one orientation, or sign of a Gram derivative.
No check here certifies a limit in d or reproduces an unknown author's script.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial, gcd, isqrt


@lru_cache(None)
def divisors(n):
    return tuple(k for k in range(1, n+1) if n % k == 0)


@lru_cache(None)
def mu(n):
    sign = 1
    for p in range(2, isqrt(n)+1):
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            sign = -sign
    return sign if n == 1 else -sign


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def sum_pair_checks():
    odd_sf = [n for n in range(1, 257, 2) if mu(n)]
    assert len(odd_sf) == 105
    counts = [0, 0, 0]
    for a, b in product(odd_sf, repeat=2):
        g = gcd(a, b)
        for cutoff in (2, 5, 11, 31):
            small = [p for p in divisors(g)
                     if p > 1 and len(divisors(p)) == 2 and p <= cutoff]
            large = [p for p in divisors(g)
                     if p > cutoff and len(divisors(p)) == 2]
            got = sum(all((a//h) % p or (b//h) % p for p in small)
                      for h in divisors(g) if gcd(h, (a//h)*(b//h)) == 1)
            assert got == 2**len(large)
            counts[0] += 1
            counts[1] += int(got != 1)  # wrong: leave the original multiplicity
        weight = lambda k: ((7*k+4) % 15)-7
        one = sum(sum(mu(q//j)*weight(j) for j in divisors(q))
                  for q in divisors(g))
        assert one == weight(g)
        counts[2] += 1
    assert counts[1] > 0
    return counts


def gcd3_checks():
    total = bad_without_9 = 0
    for a, b in product(range(1, 512, 2), repeat=2):
        g = gcd(a, b)
        admiss = [] if g % 3 else [h for h in divisors(g//3) if gcd(h, 6) == 1]
        fixed = sum(mu(h)*(int(g % (3*h) == 0)-int(g % (9*h) == 0)) for h in admiss)
        raw = sum(mu(h) for h in admiss)
        assert fixed == int(g == 3)
        bad_without_9 += raw != fixed
        total += 1
    assert bad_without_9 > 0
    return total, bad_without_9


def hb_checks():
    max_x = 320
    C = [0]+[chi(n) for n in range(1, max_x+1)]
    M = [0]+[mu(n)*chi(n) for n in range(1, max_x+1)]
    unit = [0, 1]+[0]*(max_x-1)
    def conv(a, b):
        return [0]+[sum(a[i]*b[n//i] for i in divisors(n)) for n in range(1, max_x+1)]
    def power(a, j):
        f = unit
        for _ in range(j):
            f = conv(f, a)
        return f
    assert conv(M, C) == unit
    rows, interval, bad, nonzero_remainders = 0, 0, 0, 0
    for y in (2, 3, 5, 7, 11, 13, 17):
        S = M[:y+1]+[0]*(max_x-y)
        D = [v-w for v,w in zip(unit, conv(S, C))]
        assert not any(D[:y+1])
        for j in (2, 3, 4):
            summands = []
            for i in range(1,j+1):
                term = conv(power(S,i),power(C,i-1))
                summands.append([(1 if i%2 else -1)*comb(j,i)*v for v in term])
            rem = conv(M,power(D,j))
            assert not any(rem[:y**j+1])
            for n in range(1,max_x+1):
                value = sum(term[n] for term in summands)
                assert value+rem[n] == M[n]
                rows += 1
                nonzero_remainders += rem[n] != 0
                if j == 2 and y < n <= y*y:
                    assert value == summands[1][n]
                    interval += 1
                    bad += value != -summands[1][n]
    assert bad and nonzero_remainders
    return rows,interval,bad,nonzero_remainders


def integ(poly,lo=F(0),hi=F(1)):
    return sum(F(c,j+1)*(hi**(j+1)-lo**(j+1)) for j,c in enumerate(poly))


def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c


def cen(v):
    # alpha = 3x^2-2x^3 on [0,1] with constant extensions; a genuine shifted integral.
    pts=sorted({F(0),F(1)} | {z for z in (-v,1-v) if 0 < z < 1})
    ans=F(0)
    for l,r in zip(pts,pts[1:]):
        x=(l+r)/2+v
        if x <= 0:
            w=[1]
        elif x >= 1:
            w=[-1]
        else:
            w=[F(1),F(0),F(0),F(0)]
            for k, c in ((2,-6),(3,4)):
                for j in range(k+1):
                    w[j]+=c*comb(k,j)*v**(k-j)
        ans+=integ(mul([0,6,-6],w),l,r)
    return ans


def inv(a):
    n=len(a)
    aug=[row[:] + [F(i==j) for j in range(n)] for i,row in enumerate(a)]
    for j in range(n):
        i=next(i for i in range(j,n) if aug[i][j])
        aug[j],aug[i]=aug[i],aug[j]
        p=aug[j][j]
        aug[j]=[v/p for v in aug[j]]
        for i in range(n):
            if i!=j:
                k=aug[i][j]
                aug[i]=[v-k*w for v,w in zip(aug[i],aug[j])]
    return [row[n:] for row in aug]


def gram_tests():
    # H(x)=x^6(1-x)^6 on [0,1], zero outside. Derivatives through order five match at endpoints.
    f=[F(0)]*6+[F((-1)**j*comb(6,j)) for j in range(7)]
    jets=[]
    for j in range(5):
        jets.append([(-1)**j*x for x in f])
        f=[k*f[k] for k in range(1,len(f))]
    cells,wrong,jet_rows=0,0,0
    for r in (2,3,5):
        g=[[integ(mul(jets[i],jets[j])) for j in range(r)] for i in range(r)]
        ig=inv(g)
        target=[F(v) for v in (0,0,6,-11,13)[:r]]
        psi=[[sum(ig[i][k] * (jets[k][l] if l<len(jets[k]) else 0)
                  for k in range(r)) for l in range(max(map(len,jets)))]
             for i in range(r)]
        for j in range(r):
            direct=[integ(mul(psi[i],jets[j])) for i in range(r)]
            for i,val in enumerate(direct):
                assert val == F(i==j)
                assert val == sum(ig[i][k]*g[k][j] for k in range(r))
                cells+=1
                wrong += val != (-1)**j * val
            assert target[j]-sum(a*b for a,b in zip(target,direct))==0
            jet_rows+=1
    assert wrong and cells == 38
    return cells,wrong,jet_rows


def spectral_local():
    t = F(-3,7)
    for j in range(1,15):
        prev = -t**(j-1) if j>1 else 0
        assert -t**j-t*prev == (-t if j==1 else 0)
    # Sum of coprime and shared-prime contributions = 1, with both axes present.
    x,y=F(3,11), F(-2,7)
    z=(1-x)*(1-y)
    assert (1-x-y)/z+x*y/z==1 and (1-x-y)/z != 1
    v=[F(i+1,2*i+5)**2 for i in range(6)]
    scalar=F(1)
    for a in v:
        scalar *= 1-a
    direct=F(0)
    for subset in product((0,1),repeat=len(v)):
        term=F(1)
        for selected,a in zip(subset,v):
            if selected: term *= -a
        direct+=term
    assert direct==scalar and scalar>0


def main():
    tests=[F(i,8) for i in range(-13,14)]
    assert all(cen(v)+cen(-v)==0 for v in tests)
    assert all(cen(v)!=0 for v in tests if v)
    print("centered integral: 27 exact reflected shifts; 26 fail if their mirror is omitted")
    print("relaxed multiplicity / unit-multiplicity mutant / gcd inversion:", *sum_pair_checks())
    print("exact gcd=3 / rejected no-9 mutant:", *gcd3_checks())
    print("HB full / interval / sign mutant / nonzero tails:", *hb_checks())
    print("Gram cardinal / wrong derivative sign / compensated jets:", *gram_tests())
    spectral_local()
    print("PASS: exact finite arithmetic, profile/Gram integrals and local spectral identities only")


if __name__ == "__main__":
    main()
