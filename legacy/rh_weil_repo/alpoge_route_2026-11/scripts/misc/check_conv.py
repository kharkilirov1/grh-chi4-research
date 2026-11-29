import numpy as np
from scipy.integrate import quad
from sympy import primerange
c=196.0; T=np.log(c)
chi=lambda n: 0 if n%2==0 else (1 if n%4==1 else -1)
H0=lambda t: 2*t-4*(1-np.exp(-t/2))
rhs=sum(chi(n)*np.log(n)/np.sqrt(n)*H0(T-np.log(n)) for n in range(1,196))
pp=[(p**k,np.log(p),(1 if p%4==1 else -1)**k) for p in primerange(3,196) for k in range(1,6) if p**k<196]
R=lambda t: sum(ch*lp*n**-0.5*(t-np.log(n)) for n,lp,ch in pp if np.log(n)<t)
B=lambda x: 1.0 if (int(np.floor(x))%4 in (1,2)) else 0.0
k=lambda u: np.exp(-u/2)*B(np.exp(u))
pts=sorted(set([np.log(n) for n in range(1,197)]+[T-np.log(n) for n,_,_ in pp]))
pts=[p for p in pts if 0<p<T]
lhs=quad(lambda u: k(u)*R(T-u),0,T,points=pts,limit=2000)[0]
print("R(log196)=",R(T)," LHS(k*R)=",lhs," RHS=",rhs)
