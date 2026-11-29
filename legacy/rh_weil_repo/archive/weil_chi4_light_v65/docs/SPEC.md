# SPEC: rigorous interval certificates, Target A for GRH(chi_4), c in [25.21, 61.0]

Environment: Ubuntu 24.04, 2 cores, gcc 13.3 with gmp.h (link -lgmp), NO mpfr.h, Python 3.12 with mpmath 1.4.1 only (NO numpy/scipy).
Existing harness: /home/antigravity/cert_chain_27_61.py (read it: precompute_SD_iv, iv_cholesky_and_inv, build_hybrid_schur_odd_iv, certify_point_iv).

## Operator in the sine/cosine basis on [-a,a], 2a = log c, omega_m = m*pi/a
Prime powers k = p^r <= c, p odd prime: y_k = r log p, W_k = log p * chi4(p)^r / sqrt(k).
S_m = a_m + sum_k W_k sin(omega_m y_k),  a_m = Im psi(3/4 + i omega_m/2)/2 - tail_sin (see code; a_m in [pi/4 - 1/(2 omega_m^2), pi/4] for large m).
D_m = diag_arch(m) - sum_k 2 W_k (1 - y_k/(2a)) cos(omega_m y_k), diag_arch = log(4/pi) + Re psi(3/4+i omega_m/2) + Re psi'(...)/(4a) - tail_cos/a.
ODD sector (index m>=1): Q_mm = D_m - S_m/(pi m);  Q_mn = -2(-1)^{n-m}(n S_m - m S_n)/(pi(n^2-m^2)).
EVEN sector (index 0..): Q_00 = D_0; Q_0n = -(-1)^n sqrt2 S_n/(pi n); Q_nn = D_n + S_n/(pi n);
   Q_nm = -2(-1)^{n-m}(m S_m - n S_n)/(pi(n^2-m^2))  (n,m>=1).
(Signs/formulas exactly as in cert_chain_27_61.py; that code is the reference.)

## Goal (monotone forks)
For consecutive nodes c1<c2:  UB(lam0_even(c1)) < min( LB(lam0_odd(c2)), LB(lam1_even(c2)) ).
Chain: 25.21, 27.7, 28.0, 30.3, 32.6, 35.0, 37.3, 39.6, 42.0, 44.7, 47.4, 50.1, 52.8, 55.5, 58.2, 61.0.

## Mandatory rigor fixes
1. REMOVE gamma_tail. Infinite tail must enter as a Loewner inequality INSIDE the matrix before Cholesky.
2. lam1_even must come from its own even-sector Schur-complemented matrix (not odd schur_retention).
3. REMOVE platt_c2_tail_bound_iv entirely (no zeros of L used anywhere).
4. psi values must be rigorous enclosures (current code uses non-interval mp.psi + guessed guard: NOT rigorous).
   Use recurrence psi(z) = psi(z+K) - sum_{j<K} 1/(z+j) and Stirling psi(w) = log w - 1/(2w) - sum_{k=1}^{n} B_{2k}/(2k w^{2k}) + R,
   |R| <= |B_{2n+2}|/((2n+2)|w|^{2n+2}) * sec^{2n+2}(arg(w)/2)  (for Re w>0), all in real interval arithmetic on Re/Im parts.

## Tail architecture (3 blocks): prefix [.. M], mid [M+1..N_mid], tail n > N_mid
Assume a PROVEN Loewner bound  Q|_{n>N_mid} >= mu_tail * I  (mu_tail>0).  Then
  Q >= [[Q_{<=Nmid}, B],[B^T, mu I]]  and Schur complement of mu I gives the N_mid-matrix
  Qred = Q_{<=Nmid} - (1/mu) sum_{n=Nmid+1}^{Z} b_n b_n^T - (1/mu) sum_{n>Z} b_n b_n^T,  b_n = column n restricted to rows <= N_mid.
For n>Z: Taylor 1/(n^2-m^2) = sum_{k<KT} m^{2k}/n^{2k+2} + m^{2KT}/(n^{2KT}(n^2-m^2)), giving b_n = V c_n + r_n
 (V: N_mid x 2KT built from m-powers and S_m; c_n: 2KT vector of n-powers times (-1)^n, S_n).
 Young: (Vc+r)(Vc+r)^T <= (1+eta) V c c^T V^T + (1+1/eta) r r^T, and sum_n r_n r_n^T <= (sum_{m<=Nmid,n>Z} R_mn^2) I.
 G = sum_{Z<n<=Zmom} c_n c_n^T computed EXACTLY (16x16), n>Zmom bounded by weighted diagonal Cauchy-Schwarz
 (weights w_r, factor sum w_r; NOT the naive 2KT factor — that over-subtracts ~50 along the k=0 direction).
 Subtract (1+eta)/mu V G V^T + rem*I from Qred, then reverse-ordered interval Cholesky.
 LB(lam0) = 1/||L^{-1}||_F^2 ; LB(lam1_even) = 1/||L^{-1}(I - v v^T)||_F^2 (v = approx ground vector, unit, in interval);
 UB(lam0_even) = interval Rayleigh quotient of a finite trial vector on the (unreduced) finite even matrix (upper bound valid by min-max).

## OPEN: proving Q|_{n>N_mid} >= mu_tail I rigorously
Crude: min_{n>N} Q_nn - ||offdiag tail||. Offdiag decomposes:
 (nS_m - mS_n)/(n^2-m^2) = (S_m+S_n)/(2(n+m)) + (S_m-S_n)/(2(n-m)).
 Hankel part: Hilbert-type, norm <= pi*sup|S|... ; arch-only part (S=pi/4): -(1/2)(-1)^{n-m}/(n+m) = -(1/2) D H D, H Hilbert matrix (PSD, norm<=pi).
 Divided-difference part of sin(omega_n y_k): Toeplitz, symbol bounded by max(theta,2pi-theta), theta = pi y_k/a.
These crude bounds lose the chi4 sign cancellations; need something sharper (windows / banded Cholesky / IMS) to keep N_mid ~ hundreds up to c=61.
