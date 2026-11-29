import sympy as s, numpy as np, mpmath as mp
from math import lcm, log
def G(p,a): return s.Matrix([[0,1,1,p],[1,0,1,1],[1,1,0,p+1-a],[p,1,p+1-a,0]])
P,A=s.symbols("p a"); print(s.factor(G(P,A).det()))
for p in (5,13,17,29):
    n=1+sum((y*y-x**3+x)%p==0 for y in range(p) for x in range(p)); a=p+1-n
    print(p,n,a,G(p,a).det())
    if p==13: print(np.linalg.eigvalsh(np.array(G(p,a),dtype=float)))
# u,v reduction
f1,f2,D,Gm=[s.Matrix([1 if i==j else 0 for i in range(4)]) for j in range(4)]
g=G(P,A); u=D-f1-f2; v=Gm-f1-P*f2
ip=lambda x,y:(x.T*g*y)[0]
print("u.f1,u.f2,v.f1,v.f2:",[s.simplify(ip(x,y)) for x in (u,v) for y in (f1,f2)])
print("-Gram(u,v):",[s.expand(-ip(u,u)),s.expand(-ip(u,v)),s.expand(-ip(v,v))])
mp.mp.dps=40; L=lambda z: mp.dirichlet(z,[0,1,0,-1]); rho=mp.findroot(L,.5+6j)
print(mp.nstr(rho,25), mp.nstr(abs(1/(rho*(rho-1))),20))
N=10; Dd=lcm(*range(1,N+1))
rows=[(n,n//lcm(*(d for d in s.divisors(n) if d<n)),Dd//n-Dd//N) for n in range(3,N+1,2)]
print(Dd,rows,sum((-1)**((n-1)//2)*log(v)*w/Dd for n,v,w in rows))
# Lambda(n)=log|B_n| check n<=200
from sympy import factorint
ok=all((log(n//lcm(*(d for d in s.divisors(n) if d<n))) - (log(list(factorint(n))[0]) if len(factorint(n))==1 else 0))<1e-12 for n in range(2,201))
print("log|B_n|=Lambda(n) for n<=200:",ok)
# irrational rotation: U on grid; check U^j g_L -> g_L numerically
Lc=log(15); t=np.linspace(0,Lc,200001)[:-1]; g=np.exp(-t/2)
best=min(((j*log(3))%Lc) for j in range(1,2000)); 
j=min(range(1,2000),key=lambda j:min((j*log(3))%Lc, Lc-(j*log(3))%Lc))
sh=(j*log(3))%Lc; gr=np.exp(-((t-sh)%Lc)/2)
print("j=",j,"shift mod L=",sh,"||U^j g - g||/||g|| =",np.sqrt(np.mean((gr-g)**2)/np.mean(g**2)))
# chi4 twist conjugation
Nn=30; odd=[k for k in range(1,Nn+1) if k%2]
chi=lambda k:[0,1,0,-1][k%4]
def T(n):
    M=np.zeros((Nn,Nn))
    for j in range(1,Nn+1):
        if n*j<=Nn: M[n*j-1,j-1]=1
    return M
Uc=np.diag([chi(k) if k%2 else 1 for k in range(1,Nn+1)])
print("U T_n U^-1 = chi(n) T_n on odd block:",all(np.allclose((Uc@T(n)@Uc.T)[np.ix_([k-1 for k in odd],[k-1 for k in odd])], chi(n)*T(n)[np.ix_([k-1 for k in odd],[k-1 for k in odd])]) for n in (3,5,7,9,11)))
