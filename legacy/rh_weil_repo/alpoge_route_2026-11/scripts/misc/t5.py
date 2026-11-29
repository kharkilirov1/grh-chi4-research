import math
def mul(x,y): return (x[0]*y[0]-2*x[1]*y[1], x[0]*y[1]+x[1]*y[0]+x[1]*y[1])
def gauss(b1,b2):
    n=lambda v:v[0]*v[0]+v[1]*v[1]; d=lambda u,v:u[0]*v[0]+u[1]*v[1]
    while True:
        if n(b1)>n(b2): b1,b2=b2,b1
        mu=round(d(b1,b2)/n(b1))
        if mu==0: return b1,b2
        b2=(b2[0]-mu*b1[0],b2[1]-mu*b1[1])
def coords(v,b1,b2):
    det=b1[0]*b2[1]-b1[1]*b2[0]
    m1=(v[0]*b2[1]-v[1]*b2[0]); m2=(b1[0]*v[1]-b1[1]*v[0])
    assert m1%det==0 and m2%det==0; return m1//det,m2//det
def hensel(x0,p,k):
    M=p**k;x=x0
    for _ in range(3*k+5): x=(x-(x*x-x+2)*pow(2*x-1,-1,M))%M
    return x
def vp(n,p):
    k=0;n=abs(n)
    while n and n%p==0:n//=p;k+=1
    return k
G1=(1,0);G2=(1,0);g1=mul((-4,3),(-4,3));g2=mul((5,-1),(5,-1))
P=(5,13,17)
print(" j | nu | log(|(U,V)|/H) | log(lam1/H) | coords in Gamma | coords in Gamma∩{p^e|U}, e=v_p(U) target | log2 max|m| ")
for j in range(1,19):
    G1=mul(G1,g1);G2=mul(G2,g2);H=22**j;C=H*H
    w2=hensel(0,2,2*j);w11=hensel(5,11,2*j)
    s2=(2*w2-1)%2**(2*j); s11=(2*w11-1)%11**(2*j)
    for nu,G,sg2 in ((1,G1,-1),(2,G2,1)):
        V,U=2*G[0]+G[1],G[1]
        lam2=(sg2*s2)%2**(2*j); lam11=(-s11)%11**(2*j)
        # CRT lambda mod 22^{2j}
        M2,M11=2**(2*j),11**(2*j)
        lam=(lam2*M11*pow(M11,-1,M2)+lam11*M2*pow(M2,-1,M11))%C
        assert (V-lam*U)%C==0
        b1,b2=gauss((1,lam),(0,C))
        m=coords((U,V),b1,b2)
        Dp=1
        for p in P: Dp*=p**vp(U,p)
        # Gamma ∩ {Dp | U}: basis (Dp, lam*Dp mod C),(0,C)
        c1,c2=gauss((Dp,(lam*Dp)%C),(0,C))
        mD=coords((U,V),c1,c2)
        nrm=math.hypot(U,V)
        print(f"{j:2d} | {nu} | {math.log(nrm/H):7.3f} | {math.log(math.hypot(*b1)/H):7.3f} | {m} | Dp={Dp} {mD} | {math.log2(max(abs(mD[0]),abs(mD[1]),1)):.2f}")
