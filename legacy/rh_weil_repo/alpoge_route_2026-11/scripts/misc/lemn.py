from fractions import Fraction
from sympy import factorint
from math import factorial
N=202
c=[Fraction(0)]*N; c[1]=Fraction(1)   # sl(z)=sum c_n z^n, sl''=-2 sl^3, sl(0)=0, sl'(0)=1
for n in range(2,N):
    # coefficient of z^{n-2} in -2 sl^3
    s=Fraction(0)
    for i in range(1,n-1):
        for j in range(1,n-1-i):
            k=n-2-i-j
            if k>=1: s+=c[i]*c[j]*c[k]
    c[n]=-2*s/(n*(n-1))
A=lambda n: c[n]*factorial(n)
print("A17=",A(17), factorint(int(A(17))))
for n in [17,49,101,201]:
    f=factorint(int(A(n)))
    print(n, {p:f.get(p,0) for p in [3,7,11,5,13]})
