import numpy as np
chi=lambda n: 0 if n%2==0 else (1 if n%4==1 else -1)
def F(d):
    N=2*d*d-1; j=np.arange(1,N+1)
    return np.sin(2*np.pi*np.outer(j,j)/(4*d*d))/d, j
for d in [3]:
    M,j=F(d); ev=np.linalg.eigvalsh(M)
    print("d=3: F^2=I err",np.abs(M@M-np.eye(len(j))).max()," signature (+,-)=",(ev>0).sum(),(ev<0).sum())
d=15; M,j=F(d)
def w(r):
    v=np.array([np.sqrt(r/d)*chi(jj//(d*r)) if jj%(d*r)==0 else 0.0 for jj in j]); return v
rs=[1,3,5,15]; W=np.array([w(r) for r in rs])
Bm=W@M@W.T; pred=np.array([[chi(r)*chi(s)/np.sqrt(r*s) for s in rs] for r in rs])
print("d=15: max|B-pred|=",np.abs(Bm-pred).max()," eig=",np.round(np.linalg.eigvalsh(Bm),10))
# S5 DH fixed vector
k=0.28407904; A=(2/np.sqrt(5))*np.array([[np.sin(2*np.pi/5),np.sin(4*np.pi/5)],[np.sin(4*np.pi/5),-np.sin(2*np.pi/5)]])
print("S5 (1,k) ->",A@np.array([1,k]))
