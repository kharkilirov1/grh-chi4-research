"""Exact control for the constrained inverse improvement.

Prediction recorded before execution:
  Each of 20 independent positive blocks has one spurious negative direction
  under the old Euclidean-projection bound; the constrained bound has none.
  The old-minus-new tail penalty has rank one per block and is PSD.
  Fifty integer-input controls must verify the identity exactly, not in floats.
"""
import json
import random
import sympy as S


def schur_data(delta, T, Y):
    inv = delta.inv()
    gt = T.T*T
    H = T.T*inv*T
    F = T.T*inv*Y
    Pi = gt.inv()*T.T*Y
    Kbase = Y.T*inv*Y
    Kold = Kbase - Pi.T*F - F.T*Pi + Pi.T*H*Pi
    Knew = Kbase - F.T*H.inv()*F
    E = Pi - H.inv()*F
    return tuple(S.simplify(x) for x in (Kold, Knew, E.T*H*E))


def main():
    delta = S.diag(1, 9)
    T = S.Matrix([1, 1])
    t = T/S.sqrt(2)
    r = S.Matrix([1, -1])/S.sqrt(2)
    Y = S.Matrix.hstack(r, 10*t-4*r)
    AV = S.diag(S.Rational(2, 5), 10)
    full = S.Matrix([[S.Rational(2,5), 0, 1], [0,10,-4], [1,-4,5]])
    old, new, correction = schur_data(delta, T, Y)
    assert old-new == correction
    assert correction.rank() == 1
    assert correction.is_positive_semidefinite is True
    assert full.is_positive_definite is True
    for shift in (S.Rational(0), S.Rational(1,100)):
        kappa = 1/(1-shift)
        So = AV-shift*S.eye(2)-kappa*old
        Sn = AV-shift*S.eye(2)-kappa*new
        assert So.det() < 0
        assert Sn.is_positive_definite is True
        assert (full-shift*S.eye(3)).is_positive_definite is True
        print(json.dumps({
            'shift':str(shift),
            'old_penalty':str(old), 'new_penalty':str(new),
            'correction_rank_per_block':correction.rank(),
            'old_schur_determinant':str(So.det()),
            'new_schur_determinant':str(Sn.det()),
            'full_minimum_approx':min(float(S.re(x.evalf())) for x in full.eigenvals()),
            'twenty_blocks':{'full_operator_negative_eigenvalues':0,
                            'old_comparison_negative_eigenvalues':20,
                            'new_comparison_negative_eigenvalues':0}
        }))
    rng=random.Random(20261128)
    trials=0
    while trials<50:
        n,rk,p=6,2,3
        delta=S.diag(*[rng.randrange(1,20) for _ in range(n)])
        T=S.Matrix(n,rk,[rng.randrange(-3,4) for _ in range(n*rk)])
        if T.rank()<rk: continue
        Y=S.Matrix(n,p,[rng.randrange(-3,4) for _ in range(n*p)])
        old,new,correction=schur_data(delta,T,Y)
        inv=delta.inv()
        Fop=inv-inv*T*(T.T*inv*T).inv()*T.T*inv
        Z=S.Matrix.hstack(*T.T.nullspace())
        assert Fop==Z*(Z.T*delta*Z).inv()*Z.T
        assert old-new==correction
        assert correction.rank()<=rk
        assert new==Y.T*Fop*Y
        trials+=1
    print(json.dumps({'exact_integer_input_controls':trials,'all_identities':True}))


if __name__=='__main__': main()
