"""Enclose regularized infinite Gram generators. All numeric acceptance bounds
use outward mpmath intervals converted to integer dyadics for GMP. No zeros.
S_n is enclosed by a polynomial in Z/n plus the exact prime sine sum.
"""
import math,sys,time,argparse,json
from pathlib import Path
from fractions import Fraction
import mpmath as mp
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent
sys.path[:0]=[str(ROOT/'cert_engine'),str(ROOT/'audit_v62')]
from build_q import get_prime_powers_iv,precompute_SD_iv
from digamma_iv import _get_bernoulli_iv,psi_0_1_3q_iv
from iv_bridge import iv_to_scaled_pair,scaled_pair_to_iv
from direct_tail import lb,floor6
mp.mp.dps=mp.iv.dps=180
iv=mp.iv; P=700

def sym(r):
    r=abs(r).b; return iv.mpf([-r,r])
def upper(r):return iv.mpf(r.b)
def iconv(a,b):
    out=[iv.mpf(0) for _ in range(len(a)+len(b)-1)]
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return out

def arch_poly(c,Z,L=24,Jtail=65):
    # psi(x+i beta n) = log(i beta n)+log(1-i*x/(beta*n))
    # -1/(2 z) - sum B_2k/(2k z^(2k)) + bounded Stirling remainder.
    ell=iv.log(iv.mpf(c)); beta=iv.pi/ell; bz=beta*Z; x=iv.mpf(3)/4; r=x/bz
    K=L//2; bern=_get_bernoulli_iv(K+1,iv.dps)
    pol=[iv.mpf(0) for _ in range(L+1)]; pol[0]=iv.pi/4
    I=iv.mpc(0,1); q=-I*r
    for j in range(1,L+1):pol[j]+=((-1)**(j+1)*(q**j)/j).imag/2
    err=r**(L+1)/(2*(L+1)*(1-r))
    for p,coef in [(1,-iv.mpf(1)/2)]+[(2*k,-bern[k]/(2*k)) for k in range(1,K+1)]:
        assert (p*r).b<1
        for j in range(L-p+1):
            pol[p+j]+=(coef*(-I/bz)**p*((-1)**j*math.comb(p+j-1,j))*(q**j)).imag/2
        j=L-p+1
        err+=abs(coef)/2/bz**p*math.comb(p+j-1,j)*r**j/(1-p*r)
    p=2*K+2
    err+=abs(bern[K+1])/(2*p)*(iv.sqrt(2)/bz)**p
    # boundary sine integral: subtract sum c^{-alpha} w/(alpha²+w²)
    # geometric expansion in (alpha/w)², exact alternating remainder.
    wz=2*bz; J=(L+1)//2
    for j in range(Jtail):
        al=iv.mpf(2*j)+iv.mpf('1.5'); cp=iv.exp(-ell*al)
        for k in range(J):pol[2*k+1]-=cp/wz*(-1)**k*(al/wz)**(2*k)
        err+=cp/wz*(al/wz)**(2*J)
    err+=iv.exp(-ell*(2*Jtail+iv.mpf('1.5')))/(1-iv.exp(-2*ell))/wz
    return pol,upper(err)

def moments(c,Z,pmax,L=24,J=32,JEM=32):
    pol,eps=arch_poly(c,Z,L); pmax0=pmax; pmax+=2*L
    bern=_get_bernoulli_iv(JEM,iv.dps); pure={}; diffs={}; logdiffs={}; n0=Z+1
    for p in range(2,pmax+1):
        v=iv.mpf(Z)/(p-1)-iv.mpf(1)/2; rising=iv.mpf(1)
        for j in range(1,JEM+1):
            rising*=p if j==1 else (p+2*j-3)*(p+2*j-2)
            term=bern[j]*rising/(math.factorial(2*j)*iv.mpf(Z)**(2*j-1)); v+=term
        pure[p]=v+sym(term)
        arr=[(iv.mpf(Z)/(n0+k))**p for k in range(J+1)]; dd=[arr[0]]
        for j in range(J):arr=[arr[k+1]-arr[k] for k in range(len(arr)-1)];dd.append(arr[0])
        diffs[p]=dd
        # Float logs select a summation order only; the chosen bound is
        # evaluated and checked with intervals below.
        logdiffs[p]=[math.log(float(abs(v).b)) if float(abs(v).b)>0 else -1e300 for v in dd]
    pp=[(Fraction(n),w) for n,_,w in get_prime_powers_iv(c) if Fraction(n)<Fraction(c)]
    sine=dict(pp); cosine={}; const=iv.mpf(0)
    def add(k,v):cosine[k]=cosine.get(k,iv.mpf(0))+v
    for i,(n,w) in enumerate(pp):
        const+=w*w/2; add(n*n,-w*w/2)
        for m,v in pp[i+1:]:add(n/m,w*v);add(n*m,-w*v)
    sinmom={p:iv.mpf(0) for p in pure}; sinsq={p:const*pure[p] for p in pure}
    freqs=set(sine)|set(cosine); ell=iv.log(iv.mpf(c)); t0=time.monotonic()
    for idx,r in enumerate(sorted(freqs)):
        if any(r==Fraction(c)**k for k in range(-3,4)):
            if r in cosine:
                for p in pure:sinsq[p]+=cosine[r]*pure[p]
            continue
        theta=2*iv.pi*iv.log(iv.mpf(r.numerator)/r.denominator)/ell
        q=iv.mpc(iv.cos(theta),iv.sin(theta)); den=1-q; dist=abs(den); assert dist.a>0
        z=iv.mpc(iv.cos(n0*theta),iv.sin(n0*theta))/den; cf=[]; ratio=q/den
        for j in range(J):cf.append(z);z*=ratio
        powers=[dist**(j+1) for j in range(J+1)]
        logdist=math.log(float(dist.a)); cr=[v.real for v in cf]; ci=[v.imag for v in cf]
        for p in pure:
            dd=diffs[p]; logs=logdiffs[p]
            j=min(range(J+1),key=lambda k:logs[k]-(k+1)*logdist)
            # Always retain an outward enclosure, even if the heuristic
            # chooses a suboptimal order. Evaluate only required components.
            bound=2*abs(dd[j])/powers[j]
            if bound.b>=pure[p].b:re=im=sym(pure[p])
            else:
                rb=sym(bound)
                re=sum((cr[k]*dd[k] for k in range(j)),iv.mpf(0))+rb if r in cosine else iv.mpf(0)
                im=sum((ci[k]*dd[k] for k in range(j)),iv.mpf(0))+rb if r in sine else iv.mpf(0)
            if r in sine:sinmom[p]+=sine[r]*im
            if r in cosine:sinsq[p]+=cosine[r]*re
        if idx%25==0:print('frequencies',idx,len(freqs),'elapsed',round(time.monotonic()-t0,2),flush=True)
    pol2=iconv(pol,pol); sup=sum(abs(x) for x in pol)+sum(abs(w) for _,w in pp); eps2=2*sup*eps+eps**2
    one={};two={}
    for p in range(2,pmax0+1):
        one[p]=sum(pol[k]*pure[p+k] for k in range(len(pol)))+sinmom[p]+sym(eps*pure[p])
        two[p]=sum(pol2[k]*pure[p+k] for k in range(len(pol2)))+2*sum(pol[k]*sinmom[p+k] for k in range(len(pol)))+sinsq[p]+sym(eps2*pure[p])
    print('arch uniform error upper',str(eps.b),'freqs',len(freqs),flush=True)
    return pure,one,two,upper(sup+eps)

def far_coefficients(c,sec,Z,KT,L,J):
    # t=Z/n; B_mn=(b_m a_n-a_m b_n)/(n²-m²).
    # a_n=(-1)^n u(n); b_n=(-1)^n n v(n).
    p0=2*KT+4; pure,one,two,Ssup=moments(c,Z,p0,L,J)
    k=2/iv.pi; odd=sec=='odd'
    if odd: uu={p:k*k*two[p] for p in two};uv={p:k*one[p] for p in one};vv=pure;us=k*Ssup;vs=iv.mpf(1)
    else:uu=pure;uv={p:-k*one[p] for p in one};vv={p:k*k*two[p] for p in two};us=iv.mpf(1);vs=k*Ssup
    return uu,uv,vv,us,vs

def far_rows(c,sec,M,Z,S,KT,L,J,coeff=None):
    uu,uv,vv,us,vs=coeff if coeff is not None else far_coefficients(c,sec,Z,KT,L,J)
    k=2/iv.pi; odd=sec=='odd'; first=0 if sec=='full-even' else 1
    z=iv.mpf(Z); rows=[]
    for m in range(first,M+1):
        if odd:a=(-1)**m*k*S[m];b=iv.mpf((-1)**m*m)
        elif m==0:a=-1/iv.sqrt(2);b=iv.mpf(0)
        else:a=iv.mpf((-1)**m);b=-(-1)**m*k*m*S[m]
        r=(iv.mpf(m)/z)**2; rpow=iv.mpf(1); A=iv.mpf(0);F=iv.mpf(0);G=iv.mpf(0)
        for l in range(KT):
            p=2+2*l
            A+=rpow*(b*uu[p]-a*m*m/z*uv[p+1])/z**2
            F+=rpow*m*m*(b/z*uv[p+1]-a*vv[p])/z**2
            G+=(l+1)*rpow*(b*b*uu[p+2]/z**2-2*a*b*uv[p+1]/z+a*a*vv[p])/z**2
            rpow*=r
        # Uniform Taylor remainder <= r^KT/(1-r) t^(2KT), with
        # weighted sum bound <= Z/(2KT+1) for the base t^2.
        fac=rpow/(1-r)/(z*(2*KT+1))
        A+=sym(fac*(abs(b)*us**2+abs(a)*m*m/z*us*vs))
        F+=sym(fac*m*m*(abs(b)/z*us*vs+abs(a)*vs**2))
        # sum_{l>=KT}(l+1) r^l = r^KT*((KT+1)-KT*r)/(1-r)^2
        fac2=rpow*((KT+1)-KT*r)/(1-r)**2/(z*(2*KT+1))
        G+=sym(fac2*(abs(b)/z*us+abs(a)*vs)**2)
        rows.append((A,F,G))
    return rows

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--c',default='27.7');ap.add_argument('--sector',required=True,choices=['odd','even','full-even']);ap.add_argument('--M',type=int,required=True);ap.add_argument('--Z',type=int);ap.add_argument('--tau',default='3.46e-30');ap.add_argument('--reuse');ap.add_argument('--KT',type=int,default=40);ap.add_argument('--L',type=int,default=24);ap.add_argument('--J',type=int,default=32);ap.add_argument('--finite-only',action='store_true');ap.add_argument('--moment-input',action='store_true');args=ap.parse_args(); assert not (args.finite_only and args.moment_input)
    c=args.c;M=args.M;Z=args.Z or 2*M;sec=args.sector; code=0 if sec=='odd' else 2 if sec=='full-even' else 1; assert Z>=2*M and args.L%2==0
    rec=next(x for x in json.loads((ROOT/'audit_v62/tail_mu_direct.json').read_text())['results'] if x['c']==c and x['sector']==('odd' if code==0 else 'even'))
    t=time.monotonic();mu_num=floor6(lb(c,M,rec['B_w_num'],rec['sector'])); assert args.finite_only or mu_num>=10**6
    if args.reuse:
        with open(args.reuse) as f:
            n,k,z,R,P0,code0=map(int,f.readline().split());const=f.readline();sline=f.readline();dline=f.readline()
        assert z>=M and P0==P and code0==code
        def decode(line,N):
            v=list(map(int,line.split()));return [scaled_pair_to_iv(v[2*i],v[2*i+1],P) for i in range(N)]
        S=decode(sline,min(z,Z)+1);D=decode(dline,min(n+k,M)+1)
        if n+k<M:
            ell=iv.log(iv.mpf(c)); a=ell/2; pp=get_prime_powers_iv(c)
            al=[iv.mpf(2*j)+iv.mpf('1.5') for j in range(65)]; cp=[iv.exp(-x*ell) for x in al]
            er=iv.exp(-(iv.mpf(130)+iv.mpf('1.5'))*ell)/(1-iv.exp(-2*ell))
            for m in range(n+k+1,M+1):
                w=m*iv.pi/a; w2=w*w; re,_,tr=psi_0_1_3q_iv(w)
                tc=sum(q*(x*x-w2)/(x*x+w2)**2 for x,q in zip(al,cp))+sym(er)
                D.append(iv.log(4/iv.pi)+re+tr/(4*a)-tc/a-sum(2*v*(1-y/ell)*iv.cos(w*y) for _,y,v in pp))
            print('additional D by rigorous digamma',M-n-k,flush=True)
        if z<Z:
            pol,eps=arch_poly(c,z,args.L); ell=iv.log(iv.mpf(c)); pp=[(2*iv.pi*y/ell,w) for n,y,w in get_prime_powers_iv(c) if Fraction(n)<Fraction(c)]
            for n1 in range(z+1,Z+1):
                x=iv.mpf(z)/n1; v=iv.mpf(0)
                for coef in reversed(pol):v=v*x+coef
                v+=sum(w*iv.sin(n1*theta) for theta,w in pp)+sym(eps); S.append(v)
            print('additional S by rigorous Stirling polynomial',len(S)-z-1,'uniform error',str(eps.b),flush=True)
    else:S,D=precompute_SD_iv(c,Z,M,65)
    print('SD ready',time.monotonic()-t,flush=True)
    first=0 if code==2 else 1
    coeff=far_coefficients(c,sec,Z,args.KT,args.L,args.J) if args.moment_input else None
    rows=None if args.moment_input else [(iv.mpf(0),)*3 for _ in range(first,M+1)] if args.finite_only else far_rows(c,sec,M,Z,S,args.KT,args.L,args.J)
    path=HERE/f'rank4_{c}_{sec}_M{M}_Z{Z}{"_finite" if args.finite_only else "_moments" if args.moment_input else ""}.input'
    def put(f,seq):f.write(' '.join(f'{l} {h}' for l,h in (iv_to_scaled_pair(v,P) for v in seq))+'\n')
    with path.open('w') as f:
        f.write(f'{M} 0 {Z} {args.KT if args.moment_input else 0} {P} {code}\n');put(f,[2/iv.pi,iv.sqrt(2)/iv.pi,iv.mpf(args.tau),iv.mpf(mu_num)/10**6 if not args.finite_only else iv.mpf(2),iv.mpf(0)]);put(f,S);put(f,D)
        if args.moment_input:
            uu,uv,vv,us,vs=coeff;put(f,[us,vs])
            for l in range(args.KT):
                p=2+2*l;put(f,[uu[p],uv[p+1],vv[p],uu[p+2]])
        else:
            for row in rows:put(f,row)
    print(json.dumps(dict(path=str(path),elapsed=time.monotonic()-t,M=M,Z=Z,mu_num=mu_num,finite_only=args.finite_only,KT=args.KT,L=args.L,J=args.J)),flush=True)
if __name__=='__main__':main()
