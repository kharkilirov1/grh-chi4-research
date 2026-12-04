"""Integer block matching and independent weighted physical Gram/sweep oracles."""
from collections import defaultdict
from flint import arb, ctx


def mobius_chi(top):
    mu = [1] * (top + 1)
    prime = [True] * (top + 1)
    for p in range(2, top + 1):
        if not prime[p]:
            continue
        for n in range(p, top + 1, p):
            mu[n] *= -1
            if n != p:
                prime[n] = False
        for n in range(p*p, top + 1, p*p):
            mu[n] = 0
    return [mu[n] * (0, 1, 0, -1)[n % 4] for n in range(top + 1)]


def extract(M):
    tag, checkpoints = {}, []
    k = 1
    while 2 ** (k + 1) < len(M):
        N = 2 ** k
        root = 1
        while root**10 < k:
            root += 1
        L = min(N, 2 ** (4 + root))
        opts = []
        for r in range(L):
            starts = list(range(N + r, 2*N - L + 1, L))
            mass = sum(abs(M[n]) for n in range(N+1, 2*N+1))
            gain = sum(sum(abs(v) for v in M[y+1:y+L+1])
                       - abs(sum(M[y+1:y+L+1])) for y in starts)
            opts.append((mass-gain, r, starts))
        cost, r, starts = min(opts)
        before = len(tag)
        for y in starts:
            plus = [i for i in range(y+1, y+L+1) if M[i] == 1]
            minus = [i for i in range(y+1, y+L+1) if M[i] == -1]
            m = min(len(plus), len(minus))
            used = plus[:m] + minus[:m]
            assert sum(M[i] for i in used) == 0
            tag.update((i, y) for i in used)
        assert (sum(abs(M[n]) for n in range(N+1, 2*N+1))
                - (len(tag)-before) == cost)
        checkpoints.append((N, L, r, cost))
        k += 1
    return tag, checkpoints


def finite_gram(M, tag, left, right):
    # Genuine subintervals of I_d with both original widths; half-integral endpoints.
    d, T = (arb(left) + arb(1)/2).log(), (arb(right) + arb(1)/2).log()
    hs = (arb(1)/4, arb(2).sqrt()/4)
    sup = (T+hs[1]).exp()
    last = int(float(sup))
    assert last < sup and sup < last+1
    wt = {n: M[n]/arb(n).sqrt() for n in range(left+1, last+1) if M[n]}
    logs = {n: arb(n).log() for n in wt}
    # slots V, V_R, D_B, all incident ordered off-diagonals, Q_cell, unsigned Q_cell
    pair, sweep = [arb(0) for _ in range(6)], [arb(0) for _ in range(6)]
    for h in hs:
        for n in wt:
            for m in wt:
                lo = max(d, logs[n]-h, logs[m]-h)
                hi = min(T, logs[n], logs[m])
                if not hi > lo:
                    continue
                w = wt[n]*wt[m]*(hi-lo)/h**2
                b, c = n in tag, m in tag
                pair[0] += w
                if not b and not c:
                    pair[1] += w
                if n == m and b:
                    pair[2] += w
                if n != m and (b or c):
                    pair[3] += w
                if n != m and b and c and tag[n] == tag[m]:
                    pair[4] += w
                    pair[5] += abs(w)
        raw = [t for n in wt for t in (logs[n], logs[n]-h) if d < t and t < T]
        events = [d] + sorted(raw, key=float) + [T]
        for lo, hi in zip(events, events[1:]):
            assert lo < hi
            x = (lo+hi)/2
            active = [n for n in wt if x < logs[n] and logs[n] < x+h]
            vals = defaultdict(lambda: arb(0))
            absolute = defaultdict(lambda: arb(0))
            bb = arb(0)
            for n in active:
                if n in tag:
                    vals[tag[n]] += wt[n]
                    absolute[tag[n]] += abs(wt[n])
                    bb += wt[n]**2
            full = sum((wt[n] for n in active), arb(0))
            rem = sum((wt[n] for n in active if n not in tag), arb(0))
            pieces = [full**2, rem**2, bb, full**2-rem**2-bb,
                      sum((u**2 for u in vals.values()), arb(0))-bb,
                      sum((u**2 for u in absolute.values()), arb(0))-bb]
            for i, v in enumerate(pieces):
                sweep[i] += (hi-lo)*v/h**2
    assert all((a-b).contains(0) for a,b in zip(pair,sweep))
    assert (pair[3] - (pair[0]-pair[1]-pair[2])).contains(0)
    assert pair[5] > pair[4] and pair[2] > 0
    return pair


if __name__ == "__main__":
    ctx.prec = 140
    M = mobius_chi(2**12)
    assert M[1] == 1 and M[3] == 1 and M[5] == -1 and M[9] == 0
    tag, measures = extract(M)
    positive_tag, _ = extract([abs(v) for v in M])
    assert not positive_tag
    print(f"{len(measures)} exact offset optimizations, {len(tag)} matched "
          f"true atoms <= 4096; unsigned control matches {len(positive_tag)}.")
    for left, right in [(80, 140), (512, 552), (1600, 1660)]:
        v = finite_gram(M, tag, left, right)
        if left == 80:
            assert v[4] > 0  # asymptotic sign does not extend backwards
        else:
            assert v[4] < 0 < v[5] and v[3] < 0
        vs = [float(a) for a in v]
        print(f"X={left+0.5}; Arb pairs = independent window integration: "
              f"V={vs[0]:.7f}, V_R={vs[1]:.7f}, D_B={vs[2]:.7f}, "
              f"Q_incident={vs[3]:.7f}, Q_same_cell={vs[4]:.7f}, "
              f"same mask with erased signs={vs[5]:.7f}.")
