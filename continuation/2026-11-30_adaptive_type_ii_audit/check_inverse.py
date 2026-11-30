"""Exact, finite rational models of the inverse and two signed transfers. No prime/GRH inference."""
import json
from fractions import Fraction as F


def need(ok, label):
    if not ok:
        raise ValueError(label)


def st(q, f, i, step=1):
    return (1 + q*q)*f(i) - q*(f(i-step) + f(i+step))


def test():
    totals = {"recurrence": 0, "compact_stencil": 0, "two_green_routes": 0,
              "one_dimensional_recovery": 0, "two_dimensional_transfer": 0}
    rejected = {"unnormalized_G": 0, "wrong_sign_in_stencil": 0,
                "lost_second_transfer": 0, "absolute_source": 0}
    first_tensor = None
    for q in (F(1, 5), F(1, 2), F(2, 3), F(7, 8)):
        G = lambda j: q**abs(j)/(1-q*q)
        for i in range(-41, 42):
            target = int(i == 0)
            need(st(q, G, i) == target, ("delta", q, i))
            totals["recurrence"] += 1
            rejected["unnormalized_G"] += st(q, lambda j: q**abs(j), i) != target
            wrong = (1+q*q)*G(i) + q*(G(i-1)+G(i+1))
            rejected["wrong_sign_in_stencil"] += wrong != target

    # On a mesh one unit shift = m mesh steps. t and q=t**m are rational
    # substitutes for exp(-3/m), exp(-3), not exact real exponential values.
    P = {-4: F(2), -1: F(-7, 3), 3: F(5, 4), 7: F(-2)}
    R = {-6: F(-3, 2), 0: F(1, 3), 4: F(9, 5), 8: F(1)}
    W = {(-4, -6): F(3), (-1, 4): F(-2), (3, 0): F(5),
         (5, 7): F(2, 7), (7, 8): F(-1), (2, -3): F(3, 11)}
    for m in (1, 2, 3, 5):
        for t in (F(1, 2), F(2, 3), F(4, 5)):
            q = t**m
            green = lambda i: t**abs(i)/6
            compact = lambda i: (green(i) - q*q*t**(-abs(i))/6) if abs(i) <= m else F()
            for i in range(-2*m-1, 2*m+2):
                need(st(q, green, i, m) == compact(i), ("compact", m, t, i))
                totals["compact_stencil"] += 1

            def build(mass):
                lo, hi = min(mass)-m, max(mass)+m
                B = {x: sum((z*compact(x-a) for a, z in mass.items()), F())
                     for x in range(lo, hi+1)}

                def via_integer_shifts(i):
                    return sum((q**(abs(i-x)//m)*b/(1-q*q)
                                for x, b in B.items() if (i-x) % m == 0), F())

                def via_free_kernel(i):
                    return sum((z*green(i-a) for a, z in mass.items()), F())

                # For each i this sums EVERY nonzero term of G*B, not a geometric cutoff.
                for i in range(lo-2*m, hi+2*m+1):
                    need(via_integer_shifts(i) == via_free_kernel(i), ("two routes", m, t, i))
                    totals["two_green_routes"] += 1
                    need(6*st(t, via_integer_shifts, i)/(1-t*t) == mass.get(i, 0),
                         ("source recovery", m, t, i))
                    totals["one_dimensional_recovery"] += 1
                return via_integer_shifts

            g, h = build(P), build(R)

            def operator(f, i):
                return 6*st(t, f, i)/(1-t*t)

            for swap in (False, True):
                w = (lambda i, j: W.get((j, i), F())) if swap else (lambda i, j: W.get((i, j), F()))
                lhs = sum(z*y*w(i, j) for i, z in P.items() for j, y in R.items())
                # Mixed finite difference extends the support by one mesh step in each variable.
                X = range(-7, 10)
                Y = range(-7, 10)
                gw, hw = {i: g(i) for i in X}, {j: h(j) for j in Y}
                rhs = sum(gw[i]*hw[j]*operator(lambda a: operator(lambda b: w(a, b), j), i)
                          for i in X for j in Y)
                need(lhs == rhs, ("two coordinates", m, t, swap, lhs, rhs))
                totals["two_dimensional_transfer"] += 1
                if not swap and first_tensor is None:
                    first_tensor = str(lhs)
                wrong = sum(gw[i]*hw[j]*operator(lambda a: w(a, j), i) for i in X for j in Y)
                rejected["lost_second_transfer"] += wrong != lhs
                wrong_abs = sum(abs(z)*abs(y)*w(i, j) for i, z in P.items() for j, y in R.items())
                rejected["absolute_source"] += wrong_abs != lhs

    # Direct evaluation of the four nonzero atom pairs: -9 + 42/5 + 25/12 + 2.
    need(first_tensor == "209/60", ("fixed signed oracle", first_tensor))
    need(all(rejected.values()), ("a mutation survived all tests", rejected))
    print(json.dumps({"status": "PASSED", "exact_checks": totals, "mutations_rejected": rejected,
                      "signed_tensor_oracle": first_tensor,
                      "scope": "finite rational mesh models; no distribution or GRH verified"},
                     ensure_ascii=True, sort_keys=True))


if __name__ == "__main__":
    test()
