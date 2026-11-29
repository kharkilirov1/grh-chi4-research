# Probe of the Krein-string / canonical-system 'shape' via the Jacobi matrix of the
# spectral measure (Kac: Hamburger moment <-> 2x2 canonical system).
# NEGATIVE result: coefficients a_n DRIFT with truncation K (measure 2*sum delta_gamma
# has infinite mass / no moments), so no stable string shape emerges by naive
# discretization -- consistent with the inverse problem being ill-posed/open.
import mpmath
mpmath.mp.dps=36; mpf=mpmath.mpf
def jacobi(xs,ws,nmax):
    a=[];b=[]; p_prev=[mpf(0)]*len(xs); p_cur=[mpf(1)]*len(xs)
    norm_cur=sum(ws[i]*p_cur[i]**2 for i in range(len(xs)))
    for n in range(nmax):
        an=sum(ws[i]*xs[i]*p_cur[i]**2 for i in range(len(xs)))/norm_cur; a.append(an)
        if n>0: b.append(norm_cur/norm_prev)
        p_next=[(xs[i]-an)*p_cur[i]-((b[-1] if n>0 else mpf(0))*p_prev[i]) for i in range(len(xs))]
        p_prev=p_cur; p_cur=p_next; norm_prev=norm_cur
        norm_cur=sum(ws[i]*p_cur[i]**2 for i in range(len(xs)))
    return a,b
res={}
for K in [120,160]:
    g=[mpmath.im(mpmath.zetazero(k)) for k in range(1,K+1)]
    res[K],_=jacobi(g,[1/x**2 for x in g],20)
print(" n |  a_n(K=120)  a_n(K=160)   drift")
for n in range(20):
    print(f"{n:2d} | {float(res[120][n]):9.4f}  {float(res[160][n]):9.4f}  {float(res[160][n]-res[120][n]):+.4f}")
print("=> uniform ~+32 drift: coefficients do NOT converge with K (no finite moments). Ill-posed.")
