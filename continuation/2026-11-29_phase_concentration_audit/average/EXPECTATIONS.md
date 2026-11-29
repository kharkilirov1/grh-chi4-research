# Frozen finite expectations

Written before running `check_phase_average.py`. These are finite diagnostics, not interval certificates or proofs of asymptotics.

1. For D=5,10,24 and shifts t=1/(7D),1/(3D),1/(2D),1/D,2/D, the exact rational-cell phase integral of |A(s+t)-A(s)|²/4 must agree with the jump-correlation formula to less than 1e-60 at 80 decimal digits.
2. For D=5,10, integration of the independently evaluated, piecewise-affine rational-cell phase correlation must agree with the closed jump formula for the phase-averaged truncated energy to less than 1e-60.
3. For D=5,10,24, the exact finite-cell phase average must lie between the first 16D Fourier modes and their analytic positive-tail budget D times the omitted periodic mean-square energy.
4. For x=2,3,10,50,100,1000, the factorial/von-Mangoldt convolution must agree to less than 1e-60, the elementary harmonic error must be at most 4, and the weighted square estimate must satisfy its proved coarse bound 8 log(x)+17.
5. Exact rational computations verify the generic even periodic bump has m(F)=1/(2DT²), anchored energy D/(8T²), and mean phase budget at most 1/(2T²), after algebraically factoring out T^-2. This auxiliary function is not the arithmetic family.

No big-D phase table is duplicated here. No assertion about boundedness at phase zero for the arithmetic family is marked proved by this script.
