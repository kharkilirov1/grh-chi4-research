import mpmath, math
from chimod import assemble_chi
from chi3mod import assemble_chi3
mpmath.mp.dps=40
def rate(assemble, name):
    e={c:assemble(c,42,40)["eps0"] for c in [10,13,16,19,22]}
    # proxy-free: r from consecutive differences (equally spaced, dc=3)
    d=[e[10]-e[13], e[13]-e[16], e[16]-e[19], e[19]-e[22]]
    print(f" {name}: eps0(10..22)=", [mpmath.nstr(e[c],7) for c in [10,13,16,19,22]])
    rs=[]
    for i in range(len(d)-1):
        if d[i]>0 and d[i+1]>0:
            r=float(mpmath.log(d[i]/d[i+1]))/3; rs.append(r)
    print(f"   local r (eigenvalue gap rate): {['%.4f'%x for x in rs]}  mean~{sum(rs)/len(rs):.4f}")
    return sum(rs)/len(rs)
r4=rate(assemble_chi,"chi4 (q=4)")
r3=rate(assemble_chi3,"chi3 (q=3)")
print(f"\n r(chi3)/r(chi4) = {r3/r4:.4f}   PREDICT 4/3 = {4/3:.4f} if eigenvalue is archimedean-scaled")
