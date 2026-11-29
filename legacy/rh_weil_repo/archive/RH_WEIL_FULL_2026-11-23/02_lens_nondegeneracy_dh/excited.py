import sys; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','00_original_package','RH_PRO_PACKAGE','rh_followup','spectral'))
import analytic_engine as ae, mpmath as mp
c,N,dps=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
d=ae.assemble(c,N,4,dps); M=d['Qev']; E,V=mp.eigsy(M)
mp.mp.dps=30
L=mp.log(c); a=L/2; tn=[1]+[mp.sqrt(2)]*N; b=[2*mp.pi*n/L for n in range(N+1)]
def Xi(x):
    s=mp.mpf('0.5')+1j*x
    return mp.re(mp.power(4/mp.pi,(s+1)/2)*mp.gamma((s+1)/2)*mp.dirichlet(s,[0,1,0,-1]))
# orthogonal polys in x^2 w.r.t. Xi^2 dx
mom=[2*mp.quad(lambda x: x**(2*j)*Xi(x)**2,mp.linspace(0,45,10)) for j in range(5)]
m=[mo/mom[0] for mo in mom]
P1=lambda x: x*x-m[1]
# P2 = x^4 + p x^2 + r orthogonal to 1, x^2
A=mp.matrix([[m[1],1],[m[2],m[1]]]); rhs=mp.matrix([-m[2],-m[3]]); pr=mp.lu_solve(A,rhs); p,r=pr[0],pr[1]
P2=lambda x: x**4+p*x*x+r
print(f'c={c}: lambda0..3 =',[mp.nstr(E[j],4) for j in range(4)], ' ratios',[mp.nstr(E[j+1]/E[j],4) for j in range(3)])
print('  roots P1:',mp.nstr(mp.sqrt(m[1]),5),' roots P2 (x):',[mp.nstr(mp.sqrt(rt),5) for rt in mp.polyroots([1,p,r])])
for j,P in [(1,P1),(2,P2)]:
    v=[V[n,j]*tn[n] for n in range(N+1)]
    F=lambda z: 2*z*mp.sin(z*a)/mp.sqrt(L)*sum(v[n]/(z*z-b[n]**2) for n in range(N+1))
    xs=[mp.mpf(t) for t in ('0.3','1','1.5','2.5','4','6.5','9')]
    rat=[F(x)/(Xi(x)*P(x)) for x in xs]
    base=rat[0]
    print(f'  mode {j}: [vhat/(Xi*P_{j})] / value at x=0.3 :', ' '.join(mp.nstr(t/base,5) for t in rat))
