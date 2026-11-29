"""Corrected odd-character Weil matrices, using exact polygamma moments.
This is a Galerkin computation, not an RH proof or an interval certificate.
"""
import mpmath as mp

def assemble(c,N,q=4,dps=60,with_odd=False,sigma=None):
 q=5
 if c<=1 or N<0 or int(N)!=N:raise ValueError('Require c>1 and integer N>=0')
 mp.mp.dps=dps;L=mp.log(c);w=2*mp.pi/L;sig=mp.mpf('0.5') if sigma is None else mp.mpf(sigma);alpha=(sig+1)/2
 kap=(mp.sqrt(10-2*mp.sqrt(5))-2)/(mp.sqrt(5)-1)
 A=[0,1,kap,-kap,-1]               # DH coefficients a(n), period 5 (odd: a(-n)=-a(n))
 a=lambda n: A[n%5]
 C=int(c); cn=[mp.mpf(0)]*(C+1)    # -f'/f = sum cn(n) n^-s ; sum_{d|n} a(d) cn(n/d) = a(n) log n
 for n in range(2,C+1):
  s=a(n)*mp.log(n)
  for dd in range(2,n+1):
   if n%dd==0: s-=a(dd)*cn[n//dd]
  cn[n]=s
 pr=[(mp.log(n),cn[n]/mp.power(n,sig)) for n in range(2,C+1) if cn[n]!=0]
 def tail(b):
  # Integral_L^infty exp(i b y) G(y) dy and its y moment.
  s1=mp.mpc(0);s2=mp.mpc(0);r=mp.exp(-2*L);scale=mp.exp(-2*alpha*L)
  for k in range(10000):
   d=2*(alpha+k)-1j*b
   e=scale*r**k
   t1=e/d; t2=e*(L/d+1/d**2)
   s1+=t1;s2+=t2
   if abs(t1)<mp.power(10,-dps-10):break
  return s1,s2
 t0=mp.re(tail(0)[0]);const=mp.digamma(alpha)+mp.log(q/mp.pi)+2*t0
 As=[];Ac=[];Acy=[];pS=[];pC=[];pY=[]
 for n in range(N+1):
  b=w*n;t1,t2=tail(b)
  zz=alpha+1j*b/2
  As.append(mp.im(mp.digamma(zz))/2-mp.im(t1))
  Ac.append(-(mp.re(mp.digamma(zz))-mp.digamma(alpha))/2-(mp.re(t1)-t0))
  Acy.append(mp.re(mp.polygamma(1,zz))/4-mp.re(t2))
  pS.append(sum(W*mp.sin(b*y) for y,W in pr))
  pC.append(sum(W*mp.cos(b*y) for y,W in pr))
  pY.append(sum(W*y*mp.cos(b*y) for y,W in pr))
 sg=lambda n:(n>0)-(n<0)
 def Q(n,m):
  if n==m:
   k=abs(n);return -2*Ac[k]+const+2*Acy[k]/L-2*pC[k]+2*pY[k]/L
  return -(sg(m)*(As[abs(m)]+pS[abs(m)])-sg(n)*(As[abs(n)]+pS[abs(n)]))/(mp.pi*(n-m))
 M=mp.matrix(N+1);M[0,0]=Q(0,0)
 for m in range(1,N+1):M[0,m]=M[m,0]=mp.sqrt(2)*Q(0,m)
 for n in range(1,N+1):
  for m in range(n,N+1):M[n,m]=M[m,n]=Q(n,m)+Q(n,-m)
 E,V=mp.eigsy(M);xi=[V[abs(n),0]/mp.sqrt(2) if n else V[0,0] for n in range(-N,N+1)]
 result=dict(Qev=M,eps0=E[0],eigenvalues=E,xi=xi,poles=[w*n for n in range(-N,N+1)],L=L,N=N)
 if with_odd and N:
  O=mp.matrix(N)
  for n in range(1,N+1):
   for m in range(n,N+1):O[n-1,m-1]=O[m-1,n-1]=Q(n,m)-Q(n,-m)
  result['odd_eigenvalues']=mp.eigsy(O,eigvals_only=True)
 return result
