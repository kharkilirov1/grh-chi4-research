import numpy as np
from sympy import primerange
def R(c):
    T=np.log(c); s=0.0
    for p in primerange(3,int(c)):
        ch=1 if p%4==1 else -1; k=1
        while p**k<c:
            s+=ch**k*np.log(p)*p**(-k/2)*(T-k*np.log(p)); k+=1
    return T,s
for c in [4,14,196,1e4,1e6,1e7]:
    T,s=R(c); print(f"c={c:.0e} T={T:.4f} R={s:.6f} R/T={s/T:.4f}")
