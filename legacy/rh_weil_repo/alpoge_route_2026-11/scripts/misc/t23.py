import math, numpy as np
# T2: torus limit rho_inf = E log M( u1(1+v1 Z) + Z^2 u2(1+v2 Z) ), u=2 sin/sqrt7, v=2cos
def logM_coeffs(c):  # c ascending
    r=np.roots(c[::-1]); return math.log(abs(c[-1]))+sum(math.log(abs(x)) for x in r if abs(x)>1)
N=400; acc=0;cnt=0
for i in range(N):
  for k in range(N):
    t1=2*math.pi*(i+0.5)/N; t2=2*math.pi*(k+0.5)/N
    u1,v1=2*math.sin(t1)/math.sqrt(7),2*math.cos(t1); u2,v2=2*math.sin(t2)/math.sqrt(7),2*math.cos(t2)
    acc+=logM_coeffs([u1,u1*v1,u2,u2*v2]); cnt+=1
print("rho_inf(minus) ~", acc/cnt)
acc=0
for i in range(N):
  for k in range(N):
    t1=2*math.pi*(i+0.5)/N; t2=2*math.pi*(k+0.5)/N
    v1,v2=2*math.cos(t1),2*math.cos(t2)
    acc+=logM_coeffs([v1,v1*v1-2,v2,v2*v2-2])
print("rho_inf(plus) ~", acc/N/N)
# T3: congruences
def mul(x,y): return (x[0]*y[0]-2*x[1]*y[1], x[0]*y[1]+x[1]*y[0]+x[1]*y[1])
def hensel(f,df,x0,p,k):
    x=x0; M=p**k
    for _ in range(2*k+5): x=(x-f(x)*pow(df(x),-1,M))%M
    return x
ok=True
for j in range(1,19):
    M2,M11=2**(2*j),11**(2*j)
    w2=hensel(lambda w:w*w-w+2,lambda w:2*w-1,0,2,2*j) # omega 2-adic, v=1
    w11=hensel(lambda w:w*w-w+2,lambda w:2*w-1,5,11,2*j)
    s_w=(2*w2-1)%M2; s_pi=(2*w11-1)%M11
    G1=(1,0);G2=(1,0)
    for _ in range(2*j): G1=mul(G1,(-4,3)); G2=mul(G2,(5,-1))
    V1,U1=2*G1[0]+G1[1],G1[1]; V2,U2=2*G2[0]+G2[1],G2[1]
    c=[(V1+s_w*U1)%M2==0,(V1+s_pi*U1)%M11==0,(V2-s_w*U2)%M2==0,(V2+s_pi*U2)%M11==0]
    if not all(c): ok=False; print(j,c)
    if j in (1,2): print("j",j,"s_omega mod 2^2j =",s_w,"s_pi mod 11^2j =",s_pi, "U1,V1=",U1,V1,"U2,V2=",U2,V2)
print("congruences V1=-s_w U1 (2^2j), V1=-s_pi U1 (11^2j), V2=+s_w U2 (2^2j), V2=-s_pi U2 (11^2j) all j<=18:",ok)
