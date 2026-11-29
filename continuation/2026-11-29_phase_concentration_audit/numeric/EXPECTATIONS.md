# Frozen expectations — phase concentration audit

Written before the fresh calculations below. The earlier transient exploration file is not available; this is an independent reconstruction. The public final table, not preliminary failed calculations, supplies the reported comparison values.

1. Sieve Möbius values must satisfy the exact divisor convolution sum_{d|n} mu(d) = [n=1] through n=5000. The square-divisibility stride is p*p.
2. At D=100,1000,22027,65536 the phase-zero integral must agree with the earlier reported seven-decimal values within 8e-8. The full-precision targets retained in the tool record are checked to 2e-10.
3. Independent rational-cell integration at D=100,1000 must agree with the sorted-event calculation to 2e-11.
4. The phase-average spectral partial sum to 16D is a lower approximation. The analytic remainder is nonnegative and no larger than D times the unrepresented periodic energy. Floating arithmetic in both endpoints means the recorded enclosure is diagnostic, not an interval certificate. Do not replace the lower approximation with the exact phase mean.
5. The gcd/Jordan periodic norm must agree with independent rational-breakpoint integration at D=10,30,100 to 2e-12.
6. Increasing the Fourier cutoff from 8D to 16D must increase the partial average and decrease the remainder budget, within 1e-12 rounding allowance.
7. No phasewise inequality, infinite limit, uniform bound, or relative concentration law is certified by these finite checks. D=100 and1000 are diagnostics outside the earlier T>=10 exterior/boundary theorem range.

All results record source/expectations SHA-256. The parser must reject nonfinite values and negative tail-energy discrepancies beyond 2e-12.
