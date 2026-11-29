import numpy as np
rng=np.random.default_rng(1)
worst=1e9; viol_minA=0
for _ in range(3000):
    n,m=rng.integers(1,6,2)
    A=rng.normal(size=(n,n));A=A@A.T+0.05*np.eye(n)
    C=rng.normal(size=(m,m));C=C@C.T+0.05*np.eye(m)
    B=rng.normal(size=(n,m))
    ia=np.linalg.inv(np.linalg.cholesky(A)); ic=np.linalg.inv(np.linalg.cholesky(C))
    th=np.linalg.norm(ia@B@ic.T,2)
    if th>=1: B*=0.9/th; th=0.9
    Q=np.block([[A,B],[B.T,C]])
    lq=np.linalg.eigvalsh(Q).min()
    la,lc=np.linalg.eigvalsh(A).min(),np.linalg.eigvalsh(C).min()
    worst=min(worst,lq-(1-th)*min(la,lc))
    if lq<(1-th)*la-1e-12: viol_minA+=1
print("min[lam(Q)-(1-th)min(lamA,lamC)] =",worst)
print("cases where lam(Q) < (1-th)*lam_min(A) only:",viol_minA)
