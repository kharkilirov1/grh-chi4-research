import mpmath as mp
from sympy import primerange
mp.mp.dps=30
b=mp.mpf(3)/4; a0=mp.log(4/mp.pi)+mp.digamma(b)
def A(t): return a0+sum((1-mp.e**(-2*t*(j+b)))/(j+b)**2 for j in range(20000))/(2*t)
def R(t):
    s=0
    for p in primerange(3,int(mp.e**t)+2):
        ch=1 if p%4==1 else -1; k=1
        while k*mp.log(p)<t:
            s+=ch**k*mp.log(p)*p**(-mp.mpf(k)/2)*(t-k*mp.log(p)); k+=1
    return s
H=lambda t: 0 if t==0 else t*A(t)-2*R(t)
T=mp.log(14); rs=[1,3,5]
G=[[ (H(T-mp.log(r))+H(T-mp.log(s))-H(abs(mp.log(r)-mp.log(s))))/(2*mp.sqrt(r*s)) for s in rs] for r in rs]
G=mp.matrix(G)
print("minors:", float(G[0,0]), float(G[0,0]*G[1,1]-G[0,1]**2), float(mp.det(G)))
print("G°_35 =", float(G[1,2]-G[1,0]*G[0,2]/G[0,0]))
