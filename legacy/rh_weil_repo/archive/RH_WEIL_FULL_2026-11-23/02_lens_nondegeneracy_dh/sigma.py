import json, numpy as np, mpmath as mp
from scipy.special import digamma
def coeffs(kind,c):
    C=int(c); cn=np.zeros(C+1)
    if kind=='chi4':
        chi=lambda n: (1 if n%4==1 else -1 if n%4==3 else 0)
        for p in range(2,C+1):
            if all(p%d for d in range(2,int(p**.5)+1)):
                k=1
                while p**k<=C: cn[p**k]=chi(p)**k*np.log(p); k+=1
        q=4
    else:
        kap=(np.sqrt(10-2*np.sqrt(5))-2)/(np.sqrt(5)-1); A=[0,1,kap,-kap,-1]
        for n in range(2,C+1):
            s=A[n%5]*np.log(n)
            for d in range(2,n+1):
                if n%d==0: s-=A[d%5]*cn[n//d]
            cn[n]=s
        q=5
    return q,cn
def sigma(kind,c,x):
    q,cn=coeffs(kind,c); n=np.arange(len(cn))
    arch=np.log(q/np.pi)+np.real(digamma(0.75+0.5j*x))
    pr=sum(2*cn[k]/np.sqrt(k)*np.cos(x*np.log(k)) for k in range(2,len(cn)) if cn[k]!=0)
    return arch-pr
if __name__=='__main__':
    import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); import engine_q as ae
    c=14; N=40; d=ae.assemble(c,N,4,30); M=np.array([[float(d['Qev'][i,j]) for j in range(N+1)] for i in range(N+1)])
    rng=np.random.default_rng(1); v=rng.standard_normal(N+1)/(1+np.arange(N+1))**1.5; v/=np.linalg.norm(v)
    E_mat=v@M@v
    L=np.log(c); a=L/2; tn=np.array([1]+[np.sqrt(2)]*N); w=v*tn; b=2*np.pi*np.arange(N+1)/L
    I=0.0; X=6000.0
    for lo in np.arange(0,X,500.0):
        x=np.linspace(lo+1e-6,lo+500,500001)
        vh=2*x*np.sin(x*a)/np.sqrt(L)*((w[None,:]/(x[:,None]**2-b[None,:]**2)).sum(axis=1))
        I+=2*np.trapezoid(sigma('chi4',c,x)*vh**2,x)/(2*np.pi)
    print(f'validation chi4 c=14 random f: matrix form = {E_mat:.6f}, (1/2pi) int sigma |fhat|^2 (|x|<{X:.0f}) = {I:.6f}')
