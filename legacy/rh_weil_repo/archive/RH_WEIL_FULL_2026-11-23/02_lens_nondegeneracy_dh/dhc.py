# DH: coefficients c(n) of -f'/f, sum_{d|n} a(d) c(n/d) = a(n) log n.  Compare with chi4 Lambda.
import math, sys
N=int(sys.argv[1])
kap=(math.sqrt(10-2*math.sqrt(5))-2)/(math.sqrt(5)-1); A5=[0,1,kap,-kap,-1]
a=[0.0]+[A5[n%5] for n in range(1,N+1)]
pend=[0.0]*(N+1); c=[0.0]*(N+1)
for n in range(2,N+1):
    c[n]=a[n]*math.log(n)+pend[n]; cn=c[n]
    if cn!=0.0:
        for d in range(2,N//n+1):
            if a[d]!=0.0: pend[n*d]-=a[d]*cn
# prime-power indicator
spf=list(range(N+1))
for p in range(2,int(N**.5)+1):
    if spf[p]==p:
        for k in range(p*p,N+1,p):
            if spf[k]==k: spf[k]=p
def ispp(n):
    p=spf[n]
    while n%p==0: n//=p
    return n==1
for sig in [1.0,1.25,1.5,2.0]:
    tot=sum(abs(c[n])*n**-sig for n in range(2,N+1)); comp=sum(abs(c[n])*n**-sig for n in range(2,N+1) if not ispp(n))
    chi=sum(math.log(spf[n])*n**-sig for n in range(3,N+1,2) if ispp(n))
    print(f'N={N} sigma={sig}: DH sum|c|n^-s={tot:.4f} (non-prime-power part {comp:.4f}); chi4 sum Lambda n^-s={chi:.4f}')
mx=max(range(2,N+1),key=lambda n: abs(c[n])/math.log(n))
print(f'max |c(n)|/log n = {abs(c[mx])/math.log(mx):.3f} at n={mx} (prime power: {ispp(mx)});  chi4: <=1')
for M in [10**3,10**4,10**5,N]:
    if M<=N: print(f'  max_{{n<={M}}} |c(n)|/log n = {max(abs(c[n])/math.log(n) for n in range(2,M+1)):.3f}; #nonzero non-prime-power c(n): {sum(1 for n in range(2,M+1) if c[n]!=0 and not ispp(n))}/{M}')
