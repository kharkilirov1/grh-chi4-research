"""Explore positive step weights for the finite prime-shift operator."""
from fractions import Fraction as F
from bisect import bisect_right
import argparse,json,math
from pathlib import Path


def step_weight_ratios(c, weights, steps):
    """Return the exact-partition ratios T(phi)/phi for phi=T^(steps-1)1.

    The weights may be arbitrary-precision real numbers or outward intervals.
    Only rational comparisons determine the finite step partition.
    """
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


def run(c,q=4,steps=5):
    pp=[]
    for p in range(2,c):
        if all(p%d for d in range(2,math.isqrt(p)+1)) and p%q:
            n=p
            while n<c:
                # q=4 has only the prime 2 excluded; q=3 only the prime 3.
                if (q==4 and p!=2) or (q==3 and p!=3):
                    pp.append((n,math.log(p)/math.sqrt(n)))
                n*=p
    points=[F(1),F(c)];values=[1.0]
    history=[]
    for k in range(steps):
        newpoints=set(points)
        for r in points:
            for n,_ in pp:
                for s in [r*n,r/n]:
                    if 1<s<c:newpoints.add(s)
        newpoints=sorted(newpoints)
        newvalues=[];bounds=[]
        for a,b in zip(newpoints,newpoints[1:]):
            u=(a+b)/2
            base=values[bisect_right(points,u)-1]
            total=0.0
            for n,W in pp:
                for t in [u*n,u/n]:
                    if 1<t<c:total+=W*values[bisect_right(points,t)-1]
            newvalues.append(total)
            if base>0:bounds.append(total/base)
            elif total>0:bounds.append(float('inf'))
        history.append(dict(power=k+1,intervals=len(newvalues),collatz_upper=max(bounds),max_power_root=max(newvalues)**(1/(k+1))))
        print(history[-1],flush=True)
        points,values=newpoints,newvalues
    Path(__file__).with_name(f'prime_steps_q{q}_c{c}.json').write_text(json.dumps(history,indent=2))
    return history

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--c',type=int,default=21);a.add_argument('--steps',type=int,default=5)
    run(**vars(a.parse_args()))
