"""Independent small-matrix unit test of GMP algebra, not a Weil certificate."""
import sys,subprocess,tempfile
from pathlib import Path
import mpmath as mp
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE.parent/'cert_engine'))
from iv_bridge import iv_to_scaled_pair
mp.mp.dps=mp.iv.dps=100
for sec in (0,1,2):
 N,K,Z,R,P=3,2,9,2,350; first=0 if sec==2 else 1;d=N-first+1;M=N+K
 S=[mp.mpf(i)/7 for i in range(Z+1)];D=[mp.mpf(8+i)/2 for i in range(M+1)];tau=mp.mpf(1)/64;mu=mp.mpf(1);rho=mp.mpf(1)/2**18
 X=mp.matrix([[mp.mpf((-1)**(i+j)*(i+j+1))/2**12 for j in range(d)] for i in range(K)]);U=mp.matrix([[mp.mpf((i+1)*(j+1))/2**10 for j in range(R)] for i in range(d+K)])
 def q(m,n):
  if m>n:return q(n,m)
  if m==n:return D[m]-tau+(0 if m==0 else (-1 if sec==0 else 1)*S[m]/(mp.pi*m))
  if m==0:return -(-1)**n*mp.sqrt(2)*S[n]/(mp.pi*n)
  return -2*(-1)**(n-m)*(n*S[m]-m*S[n] if sec==0 else m*S[m]-n*S[n])/(mp.pi*(n*n-m*m))
 Q=mp.matrix([[q(i,j) for j in range(first,M+1)] for i in range(first,M+1)]);B=mp.matrix([[q(i,j) for j in range(N+1,Z+1)] for i in range(first,M+1)]);W=mp.matrix(d+K,d)
 for i in range(d):W[i,i]=1
 for i in range(K):
  for j in range(d):W[d+i,j]=-X[i,j]
 E=B.T*W; V=U.T*W; normX=sum(X[i,j]**2 for i in range(K) for j in range(d));rem=rho*(1+normX)
 A=W.T*Q*W-(E.T*E+V.T*V+rem*mp.eye(d))/(mu-tau)
 rev=mp.matrix([[A[d-1-i,d-1-j] for j in range(d)] for i in range(d)]);L=mp.cholesky(rev);p=min(L[i,i]**2 for i in range(d));norm=mp.sqrt(sum(x*x for x in E)+sum(x*x for x in V)+d*rem)
 def put(f,seq):f.write(' '.join(f'{l} {h}' for l,h in (iv_to_scaled_pair(mp.iv.mpf(z),P) for z in seq))+'\n')
 with tempfile.NamedTemporaryFile('w') as f:
  f.write(f'{N} {K} {Z} {R} {P} {sec}\n');put(f,[2/mp.iv.pi,mp.iv.sqrt(2)/mp.iv.pi,tau,mu,rho]);put(f,S);put(f,D);put(f,list(X));put(f,list(U));f.flush()
  result=subprocess.run([str(HERE.parent/'cert_engine'/'residual_iv'),f.name],capture_output=True,text=True,check=True).stdout
  assert 'STATUS PASS' in result
  for line in result.splitlines():
   t=line.split();
   if t[0] in ('min_pivot','residual_frob_bound'):
    val=p if t[0]=='min_pivot' else norm;lo,hi=map(int,t[1:]);assert mp.mpf(lo)/2**P <= val+mp.mpf('1e-95') and val-mp.mpf('1e-95')<=mp.mpf(hi)/2**P, (sec,t[0],val,lo,hi)
 print('unit test sector',sec,'PASS',flush=True)
