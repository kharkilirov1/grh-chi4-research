import mpmath as mp
chi=lambda n: 0 if n%2==0 else (1 if n%4==1 else -1)
for a in [1, mp.mpf(1)/3, mp.mpf(1)/7]:
    f=lambda u: u*mp.e**(-a*u**2)
    Sf=lambda m: (mp.sqrt(mp.pi)*(mp.pi*m/2)/(4*a**mp.mpf(1.5)))*mp.e**(-(mp.pi*m/2)**2/(4*a))  # exact ∫ u e^{-a u^2} sin(k u) du
    lhs=sum(chi(n)*f(n) for n in range(1,200)); rhs=sum(chi(m)*Sf(m) for m in range(1,200))
    print(float(a), float(lhs), float(rhs), "diff=", float(lhs-rhs))
