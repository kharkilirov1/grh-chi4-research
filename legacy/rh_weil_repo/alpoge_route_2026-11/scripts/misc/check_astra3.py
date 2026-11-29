import numpy as np
from sympy import primerange
for x in [1e4,1e6]:
    ps=np.array(list(primerange(int(x/2)+1,int(x))),dtype=float)
    ch=np.where(ps%4==1,1,-1); u=ps/x; w=u**-0.5*np.log(1/u); a=ch*w
    bp=a[ch==1].max(); bm=a[ch==-1].max()
    ex=np.where(ch==1,bp-a,bm-a)
    print(f"x={x:.0e} factorial loss/sqrt x = {np.sum(ex*np.log(ps))/x:.6f}  (pred {np.sqrt(2)*np.log(2)/4:.6f})")
# deletion effect
for x in [1e4,1e6]:
    T=np.log(x); P=np.array(list(primerange(3,int(x))),dtype=float); P3=P[P%4==3]
    h=np.exp(-np.log(P3)**0.25); A=np.cumsum(h); fl=np.floor(A); sel=np.r_[fl[0]>0, fl[1:]>fl[:-1]]
    E=P3[sel]; d=0
    for p in E:
        k=np.arange(1,40); d+=np.log(p)*np.sum((-1.0)**(k+1)*p**(-k/2)*np.clip(T-k*np.log(p),0,None))
    print(f"x={x:.0e} |E|={len(E)}  (R_E-R)/(sqrt x h(x)) = {d/(np.sqrt(x)*np.exp(-T**0.25)):.6f}")
