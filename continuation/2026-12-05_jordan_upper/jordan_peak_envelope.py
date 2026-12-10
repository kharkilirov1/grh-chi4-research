"""Continuous envelope for the complete finite Jordan residue polynomial.
Run jordan_low_zeros.py and jordan_sampled_peaks.py first; this step consumes
their certified bounds and the logged rectangular enclosures of twelve residues.
Candidates are screened by exact arithmetic modulo 2^48. The only floating-
point conversions propose integer bounds that are then verified by intervals.
"""
from pathlib import Path
from math import ceil
import re
import numpy as np
from mpmath import iv, mp
iv.dps=42
mp.dps=60
Q=iv.mpf
p=Path(__file__).with_name('jordan_sampled_peaks.log')
zero_radius=Q('1e-25')
numbers=r'([-+0-9.eE]+)'
rows=[]
for line in p.read_text().splitlines():
    if line.startswith('root '):
        boxes=[Q([l,r])+Q([-1,1])*Q('1e-40') for l,r in re.findall(r'\['+numbers+', '+numbers+r'\]',line)]
        assert len(boxes)==3
        rows.append((boxes[0]+Q([-1,1])*zero_radius,iv.mpc(boxes[1],boxes[2])))
assert len(rows)==12
g=[q[0] for q in rows]
b=[2*abs(q[1]) for q in rows]
phi=[iv.arg(q[1])/(2*iv.pi) for q in rows]
alpha=[v/g[0] for v in g]
tail=Q('0.000000001364045335')
utop=39_000_000
cutoff=Q('0.579276')
loss=sum(b)+tail-cutoff
assert loss>0
# If signed full P(u)>cutoff, then 1-cos(theta_i) <= loss/b_i
# and 1-cos(2*pi*x)>=8||x||^2 implies ||theta_i/(2*pi)||<=d_i.
d=[iv.sqrt(loss/(8*v)) for v in b]
h0=d[0].b
S=1<<48
M=S-1
tau=2*iv.pi
hess=sum(bi*(tau*ai)**2 for bi,ai in zip(b,alpha)).b

def fixed(z):
    k=int(mp.nint(mp.make_mpf(z.mid._mpi_[0])*S))
    assert abs(z*S-k)<Q('0.51')
    return k%S

def certified_ceil(z):
    k=ceil(float(z.b))+4
    assert z<k
    return k

for sign,cap0 in ((1,'0.57927783580'),(-1,'0.57928051779')):
    cap=Q(cap0)
    ph=[v-(0 if sign==1 else Q('.5')) for v in phi]
    offsets=[v-a*ph[0] for v,a in zip(ph,alpha)]
    ntop=certified_ceil(utop*g[0]/tau+ph[0]+h0)
    assert ph[0]-h0>-2
    gates=[]
    for j in range(1,len(rows)):
        aq=fixed(alpha[j]); oq=fixed(offsets[j])
        lim=certified_ceil(S*(d[j]+alpha[j]*h0)+Q('.51')*(ntop+3))
        if lim<S//2:
            gates.append((np.uint64(aq),np.uint64(oq),np.uint64(lim)))
    survivors=[]
    for t in range(-2,ntop+1,500_000):
        n=np.arange(t,min(ntop+1,t+500_000),dtype=np.int64)
        for aq,oq,lim in gates:
            # Wrap around modulo 2^64 is exact before reduction modulo 2^48.
            a=(n.astype(np.uint64)*aq+oq)&np.uint64(M)
            n=n[(a<=lim)|(a>=np.uint64(S)-lim)]
        survivors.extend(n.tolist())
    calls=0
    for n in survivors:
        centers=[]
        for a,v in zip(alpha,offsets):
            z=a*n+v
            centers.append(z-round(float(z.mid))) # subtracting any integer is valid
        work=[(Q(0),h0,0)]
        while work:
            m,h,depth=work.pop()
            angles=[tau*(c+a*m) for c,a in zip(centers,alpha)]
            v=sum(bi*iv.cos(x) for bi,x in zip(b,angles))
            dv=sum(-bi*tau*ai*iv.sin(x) for bi,ai,x in zip(b,alpha,angles))
            upper=v.b+abs(dv).b*h+hess*h*h/2
            calls+=1
            if upper<cap: continue
            assert depth<30, (sign,n,m,upper)
            work.extend(((m-h/2,h/2,depth+1),(m+h/2,h/2,depth+1)))
    print('sign',sign,'principal indices',ntop+3,'surviving',len(survivors),
          'interval tests',calls,'full supremum upper',cap+tail,flush=True)

# On the uncentered field, small Y affects the negative maximum. Direct
# independent enclosure there (the endpoint integral L may not be dropped).
from math import isqrt
limit=80
coeff=[]
for n in range(1,limit+1,2):
    j2=n*n
    p=2
    rem=n
    while p*p<=rem:
        if rem%p==0:
            j2-=j2//(p*p)
            while rem%p==0:
                rem//=p
        p+=1
    if rem>1:
        j2-=j2//(rem*rem)
    coeff.append((n*n,(1 if n%4==1 else -1)*n*j2))
# For u in [0,1.1], upper for the truncated second derivative of the
# normalized raw field: use t=n² e^-2u <= n², sum n³((n²+1.5)²+2n²)
# exp(-n²/(2exp(2.2))). For the omitted function (no derivatives needed),
# apply an integral tail from 80, and use exp(-3u/2)<=1.
yt=iv.exp(Q('1.1'))
full_hessian=sum(abs(a)*((n2+Q('1.5'))**2+2*n2)*
                 iv.exp(-n2/(2*yt**2)) for n2,a in coeff).b
gauss_tail=yt**2*(limit*limit+2*yt**2)*iv.exp(-limit*limit/(2*yt**2))
assert gauss_tail<Q('1e-100')

def raw(m):
    q=iv.exp(-2*m); norm=iv.exp(-Q('1.5')*m)
    terms=[a*iv.exp(-n2*q/2)*norm for n2,a in coeff]
    return sum(terms),sum(t*(n2*q-Q('1.5')) for t,(n2,_) in zip(terms,coeff))
raw_cap=Q('1.222574886')
lo_witness=-raw(Q('.51102296'))[0]-gauss_tail
assert lo_witness>Q('1.2225748855')
work=[(Q('.55'),Q('.55'),0)]
calls=0
while work:
    m,h,depth=work.pop()
    v,dv=raw(m)
    calls+=1
    if -v.a+abs(dv).b*h+full_hessian*h*h/2+gauss_tail < raw_cap:
        continue
    assert depth<32, (m,depth)
    work.extend(((m-h/2,h/2,depth+1),(m+h/2,h/2,depth+1)))
# For u>=1.1, |L|<=3 and normalized E<1e-14 from the companion contour proof.
assert Q('0.579280520')+3*iv.exp(-Q('1.65'))+Q('1e-14')<raw_cap
print('global maximum of negative raw field (finite 0<=u<=39M), direct low-Y certificate:',
      lo_witness,raw_cap,'interval tests',calls,flush=True)
