"""Exact rational, formal perturbation of the first odd prolate mode.

Dimensionless operator H_eta=-d^2/dy^2+4*y^2+eta*d/dy(y^2*d/dy).
Write f=y*exp(-y^2)*sum eta^j p_j(y). This checks polynomial
identities only, not the asymptotic remainder or the link to a Weil eigenvector.
No symbolic-algebra package is required.
"""
from fractions import Fraction as F
from pathlib import Path
import json

def clean(p): return {k:v for k,v in p.items() if v}
def add(*ps):
    out={}
    for p in ps:
        for k,v in p.items():out[k]=out.get(k,F(0))+v
    return clean(out)
def scale(p,x):return clean({k:v*x for k,v in p.items()})
def mul(p,q):
    out={}
    for k,v in p.items():
        for j,w in q.items():out[k+j]=out.get(k+j,F(0))+v*w
    return clean(out)
def shift(p,k):return {j+k:v for j,v in p.items()}
def diff(p):return {k-1:k*v for k,v in p.items() if k}
def L(p):return add(scale(shift(diff(p),1),4),scale(diff(diff(p)),-1),scale(shift(diff(p),-1),-2))
def P(p):return add(shift(diff(diff(p)),2),scale(shift(diff(p),1),4),scale(shift(diff(p),3),-4),mul(p,{4:F(4),2:F(-10),0:F(2)}))
def compose(p,q):
    result={};power={0:F(1)}
    for k in range(max(p,default=0)+1):
        result=add(result,scale(power,p.get(k,F(0))));power=mul(power,q)
    return result
def mellin(p):
    # y^(2m) under Mellin transform of y*exp(-y^2) gives (t)_m.
    result={};rise={0:F(1)}
    for m in range(max(p,default=0)//2+1):
        result=add(result,scale(rise,p.get(2*m,F(0))));rise=mul(rise,{1:F(1),0:F(m)})
    return result
def text(p):return {str(k):str(v) for k,v in sorted(p.items())}

def run():
    ps=[{0:F(1)}];es=[F(6)];checks=[]
    for j in range(1,4):
        rhs=scale(P(ps[j-1]),-1)
        for k in range(1,j):rhs=add(rhs,scale(ps[j-k],es[k]))
        p={};rest=dict(rhs)
        for degree in range(max(rhs),1,-2):
            coef=rest.get(degree,F(0))/(4*degree)
            p[degree]=coef;rest=add(rest,scale(L({degree:coef}),-1))
        ej=-rest.get(0,F(0));es.append(ej);ps.append(clean(p))
        residual=add(L(p),scale(rhs,-1),{0:-ej})
        assert not residual,(j,residual)
        checks.append(True)
    ms=[mellin(p) for p in ps]
    logs=[{},ms[1],add(ms[2],scale(mul(ms[1],ms[1]),F(-1,2))),add(ms[3],scale(mul(ms[1],ms[2]),-1),scale(mul(mul(ms[1],ms[1]),ms[1]),F(1,3)))]
    # Set t=3/4+w. On the critical line w=i*z/2, so w^(2k)=(-1)^k*z^(2k)/4^k.
    logz=[]
    for j in range(1,4):
        w=compose(logs[j],{0:F(3,4),1:F(1)})
        assert all(k%2==0 for k in w),(j,w)
        z={k:v*F((-1)**(k//2),2**k) for k,v in w.items()}
        z.pop(0,None);logz.append(text(z))
    result=dict(operator='H_eta=-d_y^2+4*y^2+eta*d_y(y^2*d_y)',eta='q/(pi*c)',polynomials=[text(p) for p in ps],energies=[str(e) for e in es],formal_log_mellin_nonconstant=logz,polynomial_residuals_exactly_zero=checks,scope='Formal local quasimode expansion; no remainder bound, boundary analysis, or identification with the Weil minimizer is asserted.')
    Path(__file__).with_name('prolate_expansion.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2))
if __name__=='__main__':run()
