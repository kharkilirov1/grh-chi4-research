# Frozen expectations for the boundary and first-window numerical audit

Recorded before the numerical scripts were run, 2026-11-29.

Input: pasted text of the new joint-energy response. Its named ZIP is unavailable. All code here is independent.

## Boundary square and first window

For D = 22027, 65536, 262144, 1048576, expect:

| D | boundary square | first-window energy |
|---:|---:|---:|
| 22027 | 0.0341580799852 | 0.000297591703873 |
| 65536 | 0.0282956850429 | 0.000229693583309 |
| 262144 | 0.0209275914818 | 0.000198213461026 |
| 1048576 | 0.0173329109348 | 0.000135046943468 |

Two boundary routes:
1. Integrate S over its period windows [4j+1,4j+3), summed with a digamma formula.
2. Use I_S(z)=R(ceil z)+S(z)/z and an independently generated backward R table, with its sole remote endpoint evaluated at 80 decimal digits.

Two first-window routes:
1. Integrate the squares of suffix sums of c_D(n)/n over the exact unit cells of x in [D/3,D].
2. Integrate U(u)-U(x) with exact logarithmic lengths on its unit cells, preserving the signed increments.

Refutation thresholds: boundary supplied-value or route difference > 2e-9; window supplied-value or route difference > 2e-11. Record the actual residuals. These are floating diagnostics, not interval error bounds. Expect D*delta > 3, U in [0,8/pi] at every tested integer up to D, |q_D-1| <= (1+8/pi)/log D, and boundary <=256/sqrt(log log D). Finite checks do not certify these universal inequalities.

## Discrete norm

For the two explicitly supplied examples D=5 and D=11, evaluate the full norm independently by positive step-cell integration over the entire period using 80-digit digamma evaluations. Compare with sum K_D(j)^2 for 1<=j<=200000, where K uses the backward harmonic-tail table. Expect a nonnegative gap bounded by rho^2 L_D^2/(200000-1), rho=3(1-pi/4).

Reference values:
- D5: J=0.856301201410154; gap approximately1.1114261e-6; upper bound approximately3.5967710e-6.
- D11: J=0.874598697422556; gap approximately1.1595638e-6; upper bound approximately8.7873230e-6.

Allow 2e-12 absolute discrepancy for displayed J and 2e-13 for the rounded gap/upper bound. Reject negative gap < -2e-13 or a gap exceeding the bound by >2e-13.

The author's other two unspecified cutoffs are not inferred or claimed reproduced.
