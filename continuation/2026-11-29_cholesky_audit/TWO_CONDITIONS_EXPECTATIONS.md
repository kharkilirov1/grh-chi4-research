# Expectations before any new numerical computation

Definitions: q_D(r)=log(D)^{-1} sum_{r<=a<=D} chi_4(a) Lambda(a)/a, for 2<=r<=D; b_D=B_D(D+1). Let n=D-1.

1. Exact expansion expected: I1=sum q_D(r)^2+2 b_D sum q_D(r)+(D-1)b_D^2. Thus the source's standalone column D*b_D^2 is a diagnostic, not the actual constant contribution, and the cross term is indispensable.
2. Exact mean expected: mean(q)=[psi_chi(D)-sum_{2<=a<=D}chi(a)Lambda(a)/a]/[(D-1)log D]. Centering yields I1=sum|q-mean(q)|^2+(D-1)|b_D+mean(q)|^2.
3. The proposed two separate bounds (b_D=O(D^-1/2), sum q_D^2=O(1)) are certainly sufficient. Their necessity is not an abstract consequence because cancellation of the constant vector is possible. Need check whether special arithmetic structure supplies the missing implication; do not label the statement false without this examination.
4. Sum q_D^2=O(1) does not itself assert a pointwise root-size bound for individual prime tails. Prime powers are included in psi_chi and must not silently be dropped.
5. The target norm estimate remains open even if the new deep coordinate tail is controlled, since the finite I1 and I2 grow with D and still require bounds uniform in D.
