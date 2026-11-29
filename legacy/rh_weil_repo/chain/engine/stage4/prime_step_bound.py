"""Subset of stage4/prime_step_bound.py used by cert5.py (step_weight_ratios)."""
from fractions import Fraction as F
from bisect import bisect_right


def step_weight_ratios(c, weights, steps):
    """Return the exact-partition ratios T(phi)/phi for phi=T^(steps-1)1."""
    if steps<1:raise ValueError('steps must be positive')
    points=[F(1),F(c)];values=[1]
    for k in range(steps):
        newpoints=set(points)
        for r in points:
            for n,_ in weights:
                for s in [r*n,r/n]:
                    if 1<s<c:newpoints.add(s)
        newpoints=sorted(newpoints)
        newvalues=[];ratios=[]
        for a,b in zip(newpoints,newpoints[1:]):
            u=(a+b)/2
            base=values[bisect_right(points,u)-1]
            total=0
            for n,W in weights:
                for t in [u*n,u/n]:
                    if 1<t<c:total+=W*values[bisect_right(points,t)-1]
            if not base>0:raise ArithmeticError('Schur weight is not strictly positive')
            ratios.append(total/base)
            newvalues.append(total)
        points,values=newpoints,newvalues
    return ratios,len(values)
