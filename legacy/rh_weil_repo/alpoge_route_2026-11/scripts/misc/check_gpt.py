import numpy as np, mpmath as mp
from sympy import primerange
# 1) q(log 14) constant packet
b=mp.mpf(3)/4; a0=mp.log(4/mp.pi)+mp.digamma(b)
def A(T): return a0+sum((1-mp.e**(-2*T*(j+b)))/(j+b)**2 for j in range(100000))/(2*T)
def D(c):
    T=mp.log(c); s=0
    for p in primerange(3,c):
        k=1
        while p**k<c:
            s+=2*(1 if p%4==1 else -1)**k*mp.log(p)/mp.sqrt(p)**k*(1-k*mp.log(p)/T); k+=1
    return s
print("a0=",float(a0)," q(log14)=",float(A(mp.log(14))-D(14)))
# 2) B2: max partial sums |sum_{n<N} chi4(n) n^{-1/2-ih}| for N<=2e6
n=np.arange(1,2_000_001); chi=np.where(n%2==0,0,np.where(n%4==1,1,-1))
for h in [0,10,1000]:
    ps=np.cumsum(chi*n**-0.5*np.exp(-1j*h*np.log(n)))
    print("h=",h," max|partial|=",round(float(np.abs(ps).max()),6))
# 3) Theorem 5: S(gamma1,c) ~ -m log c at first zero of L(s,chi4)
g1=float(mp.findroot(lambda t: mp.re(mp.dirichlet(0.5+1j*t,[0,1,0,-1])) , 6.02))
# refine using |L|: use known first ordinate ~6.0209489
g1=6.020948904697597
x=10**6; ps=np.array(list(primerange(3,x)))
for c in [1e3,1e4,1e5,1e6]:
    s=0
    for p in ps[ps<c]:
        k=1; ch=1 if p%4==1 else -1
        while p**k<c:
            s+=ch**k*np.log(p)*p**(-k*(0.5+1j*g1)); k+=1
    print(f"c={c:.0e}: Re S(gamma1,c)={s.real:8.3f}  -log c={-np.log(c):8.3f}  diff={s.real+np.log(c):7.3f}")
print("|L(1/2+i g1)| =", float(abs(mp.dirichlet(0.5+1j*g1,[0,1,0,-1]))))
