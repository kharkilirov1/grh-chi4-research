"""Independent Arb certificates for the smoothed reciprocal witnesses.
No floating Gram inputs are used. Coefficients use Arb logarithms.
The complete finite cotangent formula is evaluated directly, without
the C program's folded table / modular recurrence optimization.
"""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction
import csv, hashlib, json, math, time
import flint
from flint import arb, ctx

HERE=Path(__file__).resolve().parent
ctx.prec=224
PI=arb.pi()

def mobius(n):
    p,v=2,1
    while p*p<=n:
        if n%p==0:
            n//=p;v=-v
            if n%p==0:return 0
        p+=1
    return -v if n>1 else v

def chi4(n):
    return (0,1,0,-1)[n%4]

def middle_s4(p,q):
    r=p%(4*q)
    return arb(1)/2 if r in (q,3*q) else arb(int(q<r<3*q))

@lru_cache(maxsize=None)
def cot_part(p,q):
    return sum((chi4(m)*middle_s4(p*m,q)*(PI*m/(4*q)).cot()
                for m in range(1,2*q,2)),arb(0))

@lru_cache(maxsize=None)
def gram_pair(n,m):
    g=math.gcd(n,m)
    p,q=m//g,n//g
    return PI*g*(cot_part(p,q)+cot_part(q,p))/(4*n*m)

def interval(x):
    return {'arb':str(x),'lower_rational':str(x.lower().fmpq()),
            'upper_rational':str(x.upper().fmpq())}

def lambda_chi(n):
    if n<2:return arb(0)
    p=2
    while p*p<=n and n%p:p+=1
    if p*p>n:p=n
    r=n
    while r%p==0:r//=p
    return arb(p).log()*chi4(n) if r==1 else arb(0)

def main():
    start=time.monotonic()
    floating={int(r['D']):r for r in csv.DictReader((HERE/'witness_norms_10000.csv').open())}
    records=[]
    for D in [10,24,64,128,256]:
        L=arb(D).log()
        ns=[n for n in range(1,D+1) if mobius(n)*chi4(n)]
        c={n:mobius(n)*chi4(n)*(1-arb(n).log()/L) for n in ns}
        A=PI/4*sum((c[n]/n for n in ns),arb(0))
        J=arb(0)
        for i,n in enumerate(ns):
            J+=c[n]*c[n]*PI/(4*n)
            for m in ns[:i]:
                J+=2*c[n]*c[m]*gram_pair(n,m)
        Q=1-2*A+J
        psi=arb(0);core=arb(0)
        for m in range(1,D):
            psi+=lambda_chi(m)
            core+=psi*psi/(m*(m+1)*L*L)
        assert Q>0 and J>A*A and Q>core
        comparisons={}
        for name,value in [('A',A),('J',J),('Q',Q),('Q_core',core)]:
            error=abs(value-arb(float(floating[D][name])))
            assert error<arb('1e-10')
            comparisons[name]=interval(error)
        upper=Fraction(str(Q.upper().fmpq()))
        scale=100000000
        numerator=(upper.numerator*scale+upper.denominator-1)//upper.denominator
        d=arb(numerator)/scale
        assert Q<d and d<1
        zero_bound=-(1-d).log()
        records.append({'D':D,'A':interval(A),'J':interval(J),'Q':interval(Q),
                        'Q_core':interval(core),'Q_tail':interval(Q-core),
                        'floating_absolute_discrepancies':comparisons,
                        'certified_Q_upper':str(Fraction(numerator,scale)),
                        'right_zero_log_sum_upper':interval(zero_bound),
                        'right_zero_weighted_horizontal_displacement_upper':interval(zero_bound/2)})
        print('CERTIFIED',D,'Q',Q,'core',core,flush=True)
    report={'status':'PASSED','kind':'rigorous Arb interval certificates','bits':ctx.prec,
            'python_flint':flint.__version__,'grh_proved':False,'floating_input_coefficients_used':False,
            'records':records,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'elapsed_seconds':time.monotonic()-start}
    (HERE/'witness_certificates.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Finished independent verification',report['elapsed_seconds'],flush=True)

if __name__=='__main__':main()
