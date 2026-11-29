#!/usr/bin/env python3
"""Arb certificate for k=3, d=19; solves both exact complete Gram systems."""
import hashlib,json,math,time
from pathlib import Path
import flint
from flint import arb,arb_mat,ctx

H=Path(__file__).resolve().parent
ctx.prec=224
start=time.monotonic()
PI=arb.pi()

def mid_s4(a,b):
    r=a%(4*b)
    return arb(1)/2 if r in (b,3*b) else arb(int(b<r<3*b))

def cot_part(p,q):
    return sum(((1 if m%4==1 else -1)*mid_s4(p*m,q)*(PI*m/(4*q)).cot()
                for m in range(1,2*q,2)),arb(0))

def gram(n):
    Q=[]
    for q in range(1,n+1):
        co=[(1 if m%4==1 else -1)*(PI*m/(4*q)).cot() for m in range(1,2*q,2)]
        Q.append([sum((mid_s4(p*m,q)*v for m,v in zip(range(1,2*q,2),co)),arb(0))
                  for p in range(1,n+1)])
    return arb_mat(n,n,[(Q[j][i]+Q[i][j])*PI/(4*n) for i in range(n) for j in range(n)])

def cross(n,d):
    out=[]
    for i in range(1,n+1):
        g=math.gcd(i*d,n);p=i*d//g;q=n//g;L=n*d//g
        out.append(PI*(cot_part(p,q)+cot_part(q,p))/(4*L))
    return out

def interval(x):
    return {'arb':str(x),'lower_rational':str(x.lower().fmpq()),'upper_rational':str(x.upper().fmpq())}

solutions=[];states=[]
for n in (24,48):
    A=gram(n);b=arb_mat(n,1,[PI*i/(4*n) for i in range(1,n+1)])
    x=A.solve(b,algorithm='precond')
    assert all(x[i,0].is_finite() for i in range(n))
    solutions.append(x)
    delta=1-sum((b[i,0]*x[i,0] for i in range(n)),arb(0))
    states.append({'N':n,'delta':interval(delta)})
    print('solved',n,'seconds',time.monotonic()-start,flush=True)
c=[solutions[1][i,0]-(solutions[0][i//2,0] if i%2 else 0) for i in range(48)]
g=cross(48,19)
e=sum((u*v for u,v in zip(c,g)),arb(0))
assert e<0
receipt={'status':'PASSED','assertion_status':'вычислено — строгий интервальный сертификат',
 'grh_proved':False,'k':3,'N':24,'next_N':48,'d':19,'d_is_odd_squarefree':True,
 'mu_d':-1,'chi4_d':-1,'mu_chi4':1,'e':interval(e),'mu_chi4_e':interval(e),
 'negative_sign_certified':True,'states':states,'bits':ctx.prec,'python_flint':flint.__version__,
 'gram_method':'Exact rational-phase complete finite cotangent identity with Arb trigonometry',
 'solver':'arb_mat.solve algorithm=precond (certified, not approx)',
 'floating_input_coefficients_used':False,
 'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 'elapsed_seconds':time.monotonic()-start}
(H/'INTERVAL_COUNTEREXAMPLE.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(receipt,ensure_ascii=False,indent=2),flush=True)
