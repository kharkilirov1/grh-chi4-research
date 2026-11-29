def mul(x,y): return (x[0]*y[0]-2*x[1]*y[1], x[0]*y[1]+x[1]*y[0]+x[1]*y[1])
def UV(g,n):
    r=(1,0)
    for _ in range(n): r=mul(r,g)
    return r[1], 2*r[0]+r[1]      # U, V of g^n
g=[mul((-4,3),(-4,3)), mul((5,-1),(5,-1))]   # gamma^2
ok=True
for j in range(1,13):
  for k in range(j+1,19):
    for nu in (0,1):
      Uj,Vj=UV(g[nu],j); Uk,Vk=UV(g[nu],k); Um,_=UV(g[nu],k-j)
      if Uk*Vj-Vk*Uj != 2*22**(2*j)*Um: ok=False
print("same branch: det(w_j,w_k) = 2*22^{2j}*U_{k-j}  for all 1<=j<k<=18:", ok)
# cross branch: det(w_1k, w_2j) = 2*Im-part of gamma1^{2k} * conj(gamma2^{2j})  -> U of that element
def conj(x): return (x[0]+x[1], -x[1])
ok2=True
for j in range(1,19):
  for k in range(1,19):
    a=(1,0);b=(1,0)
    for _ in range(k): a=mul(a,g[0])
    for _ in range(j): b=mul(b,g[1])
    e=mul(a,conj(b)); Ue=e[1]
    U1,V1=UV(g[0],k); U2,V2=UV(g[1],j)
    if U1*V2-V1*U2 != 2*Ue: ok2=False
print("cross branch: det(w_1k,w_2j) = 2*U(gamma1^{2k} * conj gamma2^{2j}):", ok2)
