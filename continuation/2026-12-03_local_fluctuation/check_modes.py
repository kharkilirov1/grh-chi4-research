"""Fresh Arb interval certificates for a finite sum of beta zero weights; no writes."""
import json
from pathlib import Path
from flint import acb, acb_series, arb, ctx, dirichlet_char, fmpq


def calculate():
    ctx.prec = 152
    archive = (Path(__file__).resolve().parents[1] / "2026-11-29_round3"
               / "constants_zeros" / "zeros_T300" / "zero_intervals.json")
    intervals = json.loads(archive.read_text(encoding="utf-8"))
    assert len(intervals) >= 100
    c4 = dirichlet_char(4, 3)
    assert c4.is_primitive() and c4.is_real() and c4.conductor() == 4
    assert c4.parity() == 1 and c4(3) == -1 and c4(5) == 1
    a, b = arb(1)/4, arb(2).sqrt()/4
    diag = [4/(arb.pi()**2*h) for h in (a,b)]
    weights = [arb(0), arb(0)]
    rows, crosses = {}, [None, None, None]
    end = fmpq(0)
    ell = [[(arb(k)**(-tau))/tau.zeta() for k in range(1,29)]
           for tau in (arb(2), arb(fmpq(4,3)))]
    # k >= 29: ell_k <= 1/k, and gamma < 171 for the 100 intervals.
    assert arb(171)/(2*29) < arb.pi()
    for i, item in enumerate(intervals[:100], 1):
        l, r = map(fmpq, item["bracket"])
        assert end < l < r
        end = r
        left, right = c4.hardy_z(arb(l)), c4.hardy_z(arb(r))
        assert left.real * right.real < 0
        g = arb((l+r)/2, (r-l)/2)
        assert g < 171
        s = acb(arb(1)/2, g)
        val = acb_series([s,1], 2).dirichlet_l(c4)
        assert val[0].contains(0)
        dval = val[1]
        assert not dval.real.contains(0) or not dval.imag.contains(0)
        magnitude = abs(dval)
        assert magnitude > 0
        for series in ell:
            assert all(not (g*L/2).sin().contains(0) for L in series)
        for k,h in enumerate((a,b)):
            weights[k] += 2*(2*(h*g/2).sin()/(h*g*magnitude))**2
        for k,(v,threshold) in enumerate(zip(weights+[sum(weights)],diag+[sum(diag)])):
            if crosses[k] is None and v > threshold:
                crosses[k] = i
        if i in (1, 10, 20, 50, 100):
            rows[i] = (*weights, sum(weights))
        if i == 1:
            print(f"first gamma={g}, |beta'|={magnitude}")
    excess = sum(weights)-sum(diag)
    assert excess > arb(fmpq(9619,100000)) and excess < arb(fmpq(9620,100000))
    assert rows[10][2] < sum(diag) < rows[20][2]
    assert sum(weights)/2 < sum(diag)  # counting only positive ordinates fails
    assert sum(weights) < 9*sum(diag)/5
    assert weights[0] > diag[0] and weights[1] < diag[1]
    for i,row in rows.items():
        print(f"{i:3d} positive ordinates plus their conjugates: "
              f"a={row[0]}, b={row[1]}, sum={row[2]}")
    print(f"diagonal={sum(diag)}, 9/5 diagonal={9*sum(diag)/5}, excess={excess}")
    print(f"first strict crossings within the list (a,b,sum): {crosses}")
    print("100 independently sign-bracketed simple zeros; 5600 explicit box "
          "nonvanishing tests, remaining factors covered analytically.")


if __name__ == "__main__":
    calculate()
