import mpmath as mp
from sympy import primerange
b=mp.mpf(3)/4; a0=mp.log(4/mp.pi)+mp.digamma(b)
c=196; T=mp.log(c)
AT=a0+sum((1-mp.e**(-2*T*(j+b)))/(j+b)**2 for j in range(100000))/(2*T)
def E(eps):
    s=0
    for p in primerange(3,400):
        ch=1 if p%4==1 else -1; l=mp.log(p)-eps*ch; k=1
        while k*l<T:
            s+=mp.log(p)*ch**k*mp.e**(-k*l/2)*(T-k*l); k+=1
    return AT-2*s/T
for e in [0,mp.mpf(1)/400,mp.mpf(1)/200]: print("eps=",float(e)," E=",float(E(e)))
