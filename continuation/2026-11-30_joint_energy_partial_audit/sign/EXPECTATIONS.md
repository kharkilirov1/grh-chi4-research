# Frozen predictions before the independent computation

This is a finite audit of the original fixed coefficients at D=22027. It is
not a proof of TARGET or of any all-scale energy bound.

The supplied decimal table predicts I(D)=0.00661601920...,
the signed old/new cross term X(D)=0.06415217915..., and
M(D)-O(D)=0.09007937153.... The proof target of this check is only
X(D)>3/50 and M(D)-O(D)>9/100, with rigorous outward enclosures.
Any non-overlap with the rounded table intervals invalidates the corresponding
table entry. A strictly positive lower endpoint refutes the proposed universal
inequality M(D)-O(D)<=0 at this finite, admissible integer D.

Method: interval logs and endpoints computed in Arb; all subsequent jumps,
products, and rational interval integrals use Python integers with fixed
denominators and outward rounding. Floats may propose an event ordering, but
every adjacent order is verified by exact integer cross products. All equal
fractions are merged. No grid quadrature or asymptotic tail is used.

The event integral N(D) on the new band is also compared to an independently
formed finite sum of squared arithmetic tails. This equality is not inferred
from the balance residual.

Smoke cases D=11 and D=31 may use a rational artificial upper endpoint, solely
to verify the finite integration implementation. They do not fall in T>=10.

Statuses: finite interval certificate only; TARGET proved=false;
new Lean declarations=false; all-scale machine proof=false.
