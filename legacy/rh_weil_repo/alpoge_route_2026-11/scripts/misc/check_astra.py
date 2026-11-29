import numpy as np, mpmath as mp
from sympy import primerange
b=mp.mpf(3)/4; a0=mp.log(4/mp.pi)+mp.digamma(b)
def A_series(T): return a0+sum((1-mp.e**(-2*T*(j+b)))/(j+b)**2 for j in range(200000))/(2*T)
def A_fourier(T):  # independent route: <A f_T,f_T> = int |F|^2 a(xi) dxi/2pi, |F|^2 = 4 sin^2(xi T/2)/(T xi^2)
    f=lambda x: 4*mp.sin(x*T/2)**2/(T*x**2)*(mp.log(4/mp.pi)+mp.re(mp.digamma(b+1j*x/2)))/(2*mp.pi)
    return 2*mp.quadosc(f,[0,mp.inf],omega=T/2)
def D(c,eps):
    T=mp.log(c); s=0
    for p in primerange(3,c):
        k=1
        while p**k<c:
            s+=2*eps(p)**k*mp.log(p)/mp.sqrt(p)**k*(1-k*mp.log(p)/T); k+=1
    return s
chi=lambda p: 1 if p%4==1 else -1
for c in [4,196]:
    T=mp.log(c); As=A_series(T); Af=A_fourier(T)
    mix=lambda p,c=c: chi(p) if p<=mp.sqrt(c) else 1
    Dt=D(c,chi); Dm=D(c,mix)
    print(f"c={c}: A_T series={float(As):.6f} fourier={float(Af):.6f} | D_true={float(Dt):.8f} D_mix={float(Dm):.8f} | E_true={float(As-Dt):.5f} E_mix={float(As-Dm):.5f}")
J=lambda v: mp.quad(lambda u: mp.e**(-b*u)/(1-mp.e**(-u)),[v,mp.inf])
print("lower bound a0+J(log2) =",float(a0+J(mp.log(2))), " two-term version =", float(a0+2**-b/b+2**(-1-b)/(1+b)))
