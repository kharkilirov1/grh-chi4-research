from pathlib import Path
from math import gcd
import json
import numpy as np
from sympy import factorint, primitive_root

HERE = Path(__file__).resolve().parent

def chi4(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

def s(num,den):
    r=num%(4*den)
    return 0.5 if r in (den,3*den) else float(den<r<3*den)

def units_and_shape(R):
    if R==1:
        return np.array([0],dtype=np.int64),(1,)
    residues=np.array([0],dtype=np.int64)
    shape=[]
    for p,a in factorint(R).items():
        p,a=int(p),int(a)
        modulus=p**a
        if p==2 and a>=3:
            local=np.array([((-1)**e)*pow(5,k,modulus)%modulus for e in range(2) for k in range(2**(a-2))])
            shape.extend([2,2**(a-2)])
        elif p==2 and a==1:
            local=np.array([1]); shape.append(1)
        else:
            order=(p-1)*p**(a-1)
            generator=int(primitive_root(modulus))
            local=np.array([pow(generator,k,modulus) for k in range(order)])
            shape.append(order)
        co=(R//modulus)*pow(R//modulus,-1,modulus)
        residues=((residues[:,None]+co*local[None,:])%R).ravel()
    assert set(map(int,residues))=={i for i in range(R) if gcd(i,R)==1}
    return residues,tuple(shape)

results=[]
full={}
for L in range(4,49,4):
    units=np.array([u for u in range(1,L) if gcd(u,L)==1])
    a=np.array([chi4(int(u))/np.tan(np.pi*u/L) for u in units])
    direct=np.array([sum(a0*s(4*i*int(u),L) for a0,u in zip(a,units)) for i in range(L)])
    transformed=np.zeros(L)
    for R in range(1,L+1):
        if L%R: continue
        ur,shape=units_and_shape(R)
        pushed=np.bincount(units%R,weights=a,minlength=R)[ur]
        seed=np.array([s(4*int(w),R) for w in ur])
        f=np.fft.ifftn(np.conj(np.fft.fftn(pushed.reshape(shape)))*np.fft.fftn(seed.reshape(shape))).real.ravel()
        transformed[(L//R)*ur]=f
    error=float(np.max(np.abs(direct-transformed)))
    assert error<1e-11
    total=float(a.sum())
    assert abs(transformed[0])<1e-12
    assert abs(transformed[L//2]-total)<1e-11
    assert abs(transformed[L//4]-0.5*total)<1e-11
    full[L]=transformed
    results.append({'L':L,'max_fft_difference':error,'sum_a':total})

matrix_error=0.0
for j in range(1,13):
    for i in range(1,13):
        old=sum(chi4(m)/np.tan(np.pi*m/(4*j))*s(m*i,j) for m in range(1,2*j,2))
        new=0.5*sum(chi4(d)*full[4*j//d][i%(4*j//d)] for d in range(1,j+1,2) if j%d==0)
        matrix_error=max(matrix_error,abs(old-new))
assert matrix_error<1e-11
output={'status':'finite floating-point checks, not interval certificates','max_N':12,'L_checks':results,'max_H_entry_difference':matrix_error}
(HERE/'results.json').write_text(json.dumps(output,indent=2)+'\n')
print(json.dumps(output,indent=2))
