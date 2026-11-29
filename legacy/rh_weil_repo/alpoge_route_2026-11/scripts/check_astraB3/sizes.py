from math import gcd, pi, log, sqrt
chi=lambda n:[0,1,0,-1][n%4]
def forms(D):
    out=[];a=1
    while 3*a*a<=-D:
        for b in range(-a+1,a+1):
            if (b*b-D)%(4*a)==0:
                c=(b*b-D)//(4*a)
                if c<a: continue
                if c==a and b<0: continue
                if gcd(gcd(a,abs(b)),c)==1: out.append((a,b,c))
        a+=1
    return out
for f,p in ((15,3),(105,3),(105,7),(195,3)):
    D=-4*f*f; F=forms(D); G=len(F)
    k=1; ep=p**(k-1)*(p-chi(p))
    ideal=G/ep*log(p)                      # minimal log|D_f(u_p)| from J_p
    cusp=sum(2*pi*sqrt(-D)/(2*a) for a,b,c in F)   # ~ sum log|j_s|
    print(f"f={f} |G|={G} p={p} ideal part={ideal:.2f}  sum_s 2*pi*y_s={cusp:.1f}  ratio={cusp/ideal:.0f}")
