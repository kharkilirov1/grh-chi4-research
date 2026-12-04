"""Exact finite physical null twins, plus true-log interval checks (python-flint).

The lattice uses additive lengths 2,3,4 instead of the three logarithms.
It checks the *whole* output indexed by N, with common factor 1/sqrt(N)
stored symbolically. It is not a quadrature of the problem's fixed K,g.
"""
from collections import Counter
from functools import lru_cache


def factors(n):
    p = 2
    out = {}
    while p*p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0)+1
            n //= p
        p += 1
    if n > 1:
        out[n] = 1
    return out


def mu(n):
    fs = factors(n)
    return 0 if 2 <= max(fs.values(), default=0) else (-1)**len(fs)


def divs(n):
    out = [1]
    for p, k in factors(n).items():
        out = [b*p**i for b in out for i in range(k+1)]
    return out


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def clean(c):
    return {k: v for k, v in c.items() if v}


def lattice():
    K, mass = {-1: 2, 0: 5, 1: 3, 2: 1}, {0: 1, 1: 2, 3: 1}
    w = {3: 2, 5: 3, 7: 4}
    def length(n):
        return sum(w[p]*k for p, k in factors(n).items())
    ns = [3**i*5**j*7**k for i in range(9) for j in range(6)
          for k in range(5) if 2*i+3*j+4*k <= 16]
    @lru_cache(None)
    def J(d, t, flip=False):
        out = Counter()
        for n in ns:
            kernel = K.get(t-length(n), 0)
            if not kernel:
                continue
            for a in divs(n):
                weight = sum(m for g,m in mass.items() if g <= length(a)-d)
                out[n] += (mu(a)*(-1 if flip and a == 3 else 1)*chi(a)
                           *chi(n//a)*weight*kernel)
        return clean(out)

    def compute(T, X, wrong_reflection=False, flip=False):
        out = Counter()
        for t in range(-1, T+2):
            offset = X + (t if wrong_reflection else -t)
            for d in range(min(-3, -3-offset)-1, t+2):
                for n, c in J(d,t,flip).items():
                    for m, h in J(d+offset,T-t).items():
                        out[n*m] += c*h
        return clean(out)

    def oracle(T):
        # n beyond w(n)=T+2 contributes zero; ns goes to 16.
        r = Counter()
        for n in ns:
            fs = factors(n)
            if len(fs) != 1:
                continue
            p = next(iter(fs))
            KK = sum(v*K.get(T-length(n)-h, 0) for h,v in K.items())
            r[n] = -sum(mass.values())**2*chi(n)*w[p]*KK
        return clean(r)

    total = 0
    for T in [7, 9, 12, 14]:
        ref = oracle(T)
        for X in [-6, 1, T//2, T+4]:
            data = compute(T, X)
            assert data == ref and ref
            total += 1
    ref = oracle(9)
    bad1, bad2 = compute(9,1,True), compute(9,1,False,True)
    assert bad1 != ref and bad2 != ref
    def witness(bad):
        n = min(i for i in set(bad)|set(ref) if ref.get(i,0) != bad.get(i,0))
        return (n,ref.get(n,0),bad.get(n,0))
    print(f"PASS {total} exact coefficientwise lattice panels; (N,good,bad)"
          f" for wrong reflection: {witness(bad1)}; wrong mu: {witness(bad2)}.")


def real_logs():
    from flint import arb, ctx
    ctx.prec = 160
    logs = {n: arb(n).log() for n in range(1, 242)}
    count = 0
    for N in range(3, 242, 2):
        f = factors(N)
        ref = -logs[next(iter(f))] if len(f) == 1 else arb(0)
        # Check even the unaveraged min kernel for two asymmetric gate atoms.
        for i in [-3, 2, 7]:
            v, X, g, h = arb(3)/7, arb(i)/3, arb(1)/6, arb(5)/9
            a_sum = arb(0)
            for n in divs(N):
                for a in divs(n):
                    for b in divs(N//n):
                        a_sum += mu(a)*mu(b)*(logs[a]-g).min(logs[b]-X+v+logs[n]-h)
            diff = a_sum-ref
            assert diff.contains(0) and abs(diff) < arb("1e-38")
            count += 1
    print(f"PASS {count} true-log Arb local min identities: prime powers,"
          " mixed composites, all divisor multiplicities, margin <1e-38.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    lattice()
    real_logs()
