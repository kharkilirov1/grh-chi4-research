import sys, math
from flint import fmpz_poly, fmpz_mat, ctx
ctx.prec = 300
def mul(x,y): return (x[0]*y[0]-2*x[1]*y[1], x[0]*y[1]+x[1]*y[0]+x[1]*y[1])
def logM(f):
    s=math.log(abs(int(f[f.degree()])))
    for r,m in f.complex_roots():
        ab=float(abs(r).mid()); s+= m*math.log(ab) if ab>1 else 0
    return s
for a in (6,12,18,36,72):
    G1=(1,0);G2=(1,0);g1=mul((-4,3),(-4,3));g2=mul((5,-1),(5,-1))
    sA=sG=0; Lm=[];Lp=[]
    for j in range(1,a+1):
        G1=mul(G1,g1);G2=mul(G2,g2);H=22**j
        V1,U1=2*G1[0]+G1[1],G1[1];V2,U2=2*G2[0]+G2[1],G2[1]
        lm=fmpz_poly([U1*H,U1*V1,U2*H,U2*V2]); lp=fmpz_poly([H*V1,V1*V1-2*H*H,H*V2,V2*V2-2*H*H])
        c=math.gcd(U1,U2); sA+=logM(lm); sG+=math.log(c)
        if a==18: Lm.append(lm//c); Lp.append(lp)
        sP=locals().get('sP',0)
    Am=sA/a; Hn=(a+1)*math.log(22)
    print(f"a={a:3d} A^-={Am:9.4f}  (a+1)log22={Hn:9.4f}  A^- - (a+1)log22={Am-Hn:8.4f}  logG/a={sG/a:7.4f}  Kronecker slack/a={Am-sG/a:9.4f}")
    if a==18:
        Fm=fmpz_poly([1]);Fp=fmpz_poly([1])
        for f in Lm: Fm*=f
        for g in Lp: Fp*=g
        d=54
        def lc(f,r):
            n=f.degree()+r
            M=fmpz_mat([[int(f[e-i]) if 0<=e-i<=f.degree() else 0 for e in range(n)] for i in range(r)])
            return 0.5*math.log(int((M*M.transpose()).det()))
        cm,cp=lc(Fm,d),lc(Fp,d)
        print(f"  r=54: log covol(F-prim)={cm:.4f} (54 logM={54*968.28782:.4f}); log covol(F+)={cp:.4f} (54 logM={54*1070.644239:.4f})")
        print(f"  Fischer loss = {cm+cp-109740.121115:.4f}")
