"""Rigorous finite certificate for Jordan Mellin residues of Dirichlet beta.

Counts ALL zeros for 0<Im(s)<=320 by the argument principle for completed
beta; no table of zeros or finite-height GRH theorem is needed. Floating-
point work proposes disjoint disks. All proofs use outward-rounded mpmath.iv
arithmetic. Dependencies: Python 3, mpmath, NumPy, SciPy.
"""
from math import comb, log, pi
import numpy as np
from scipy.optimize import brentq
from scipy.special import bdtrc, loggamma
from mpmath import iv

iv.dps = 34
Q, Z = iv.mpf, iv.mpc
T, K = 320, 900
radius = Q('1e-9')
half, one = Q('0.5'), Q(1)
logbase = iv.log(4/iv.pi)
logs = [iv.log(Q(2*j+1)) for j in range(K)]
weights, cumulative = [], 0
den = 2**K
for j in range(K):
    cumulative += comb(K,j)
    weights.append((-1)**j * Q(den-cumulative)/den)

# For Re s>=.39, |Im s|<=321, from the Euler acceleration integral
# |beta - polynomial| <= 2^-K Gamma(sigma)/|Gamma(s)|
# <= 2^-K (1+T/sigma)exp(pi*T/2). Cauchy of radius .1 for derivatives.
tail = (1+Q(321)/Q('.39')) * iv.exp(iv.pi*321/2)/den
assert tail < Q('1e-46')
second = K*iv.log(2*K)**2 + 200*tail
realbox=Q([-1,1])*tail
complexbox=Z(realbox,realbox)

def compute_closed_count():
    # On the right vertical, Re beta(2+it)>=1-sum_{n>=3} n^-2>1/2.
    # On the top horizontal, certify Re beta(x+iT)>0 by Taylor models.
    # For x=5/4+h, |h|<=3/4, expand n^(-h) through degree D.
    D=36
    coeff=[Q(0) for _ in range(D+1)]
    remainder=Q(0)
    for w,l in zip(weights,logs):
        power=one
        base=w*iv.exp(-Q('1.25')*l)*iv.cos(T*l)
        for d in range(D+1):
            coeff[d]+=base*power
            power*=-l/(d+1)
        remainder+=abs(base)*abs(power)*(Q('.75')**(D+1))*iv.exp(Q('.75')*l)
    assert remainder<Q('1e-10')
    min_top=Q(1)
    for i in range(64):
        h=Q([Q('-.75')+Q('1.5')*i/64,Q('-.75')+Q('1.5')*(i+1)/64])
        v=Q(0)
        for vj in reversed(coeff): v=v*h+vj
        lower=(v-tail-remainder).a
        if lower<min_top: min_top=lower
    assert min_top>Q('0.2')
    val=sum(w*iv.exp(-Z(half,T)*l) for l,w in zip(logs,weights))+complexbox
    phase=T*logbase/2+iv.loggamma(Z(Q('.75'),Q(T)/2)).imag+iv.arg(val)
    count=phase/iv.pi
    assert count>Q('219.999999') and count<Q('220.000001')
    print('T =',T,'closed count = 220; certified interval',count,flush=True)
    print('minimum certified Re(beta) on top segment =',min_top,flush=True)
    assert abs(val)>Q('.001')
    print('certified |beta(1/2+320i)| =',abs(val),flush=True)
    return 220

def candidate_centers():
    # Only guesses; changing their values or missing a zero makes later assertions fail.
    js=np.arange(K)
    w=(-1.)**js*bdtrc(js,K,0.5)/np.sqrt(2*js+1)
    l=np.log(2*js+1)
    def hard(t):
        b=np.sum(w*np.exp(-1j*t*l))
        theta=t*log(4/pi)/2+loggamma(.75+.5j*t).imag
        return (b*np.exp(1j*theta)).real
    mesh=np.linspace(0.,T,20*T+1)
    vals=[hard(t) for t in mesh]
    return [format(brentq(hard,mesh[i],mesh[i+1],xtol=5e-14),'.16f')
            for i in range(len(mesh)-1) if vals[i]*vals[i+1]<0]

def certify_residues():
    count=compute_closed_count()
    centers=candidate_centers()
    assert len(centers)==count
    assert Q(centers[0])>radius and Q(T)-Q(centers[-1])>radius
    assert all(Q(b)-Q(a)>2*radius for a,b in zip(centers,centers[1:]))
    coeff=[w*iv.exp(-half*l) for w,l in zip(weights,logs)]
    total=Q(0)
    tails={8:Q(0),12:Q(0)}
    amp_rest=Q(0)
    deriv_rest=Q(0)
    min_der=Q(100)
    rows=[]
    for index,cstr in enumerate(centers,1):
        c=Q(cstr)
        terms=[a*iv.exp(Z(0,-c*l)) for a,l in zip(coeff,logs)]
        val=abs(sum(terms))+tail
        deriv=abs(sum(-v*l for v,l in zip(terms,logs)))-10*tail
        # Rouche for the degree-one Taylor polynomial with separate constant.
        assert val+second*radius**2/2 < radius*deriv, (index,cstr)
        # Symmetry s -> 1-conj(s) of the disk puts its unique zero on Re(s)=1/2.
        range_t=c+Q([-1,1])*radius
        dlow=(deriv-second*radius).a
        assert dlow>0
        if dlow<min_der: min_der=dlow
        s=Z(half,range_t)
        if index<=10:
            shifted=abs(sum(w*iv.exp(-Z(Q('2.5'),-range_t)*l)
                            for w,l in zip(weights,logs)))+tail
        else:
            # L1 upper 1+integral_1^infty x^-2.5 dx, sufficient past this height.
            shifted=Q(5)/3
        # Jordan residue modulus from the beta functional equation and Gamma recurrence.
        mr=(2**(-one/4))*(4/iv.pi)**2*abs(s-1)/2
        mr*=abs(iv.gamma((4-s)/2))*shifted/dlow
        total+=2*mr.b
        if index>1:
            amp_rest+=2*mr.b
            deriv_rest+=2*mr.b*range_t.b
        for j in tails:
            if index>j: tails[j]+=2*mr.b
        rows.append((index,cstr,str(dlow),str(mr.b)))
    assert total<Q('0.59')
    print('disjoint simple zero disks and complete positive-height count =',len(rows),flush=True)
    print('minimum certified |beta-prime(rho)| =',min_der,flush=True)
    print('twice sum of certified individual residue upper bounds =',total,flush=True)
    for j,v in tails.items(): print('twice absolute residue tail after first',j,'through T=320:',v,flush=True)
    assert amp_rest < Q('.05574') and deriv_rest < Q('.602')
    assert tails[12] < Q('0.000000001364045335')
    print('nonfundamental amplitude and derivative majorants',amp_rest,deriv_rest)
    from argparse import ArgumentParser
    parser=ArgumentParser()
    parser.add_argument('--table',help='optional per-zero TSV output')
    args=parser.parse_args()
    if args.table:
        with open(args.table,'w',encoding='utf-8') as out:
            out.write('index\tcenter (radius 1e-9)\tderivative lower\tresidue upper\n')
            for row in rows: out.write('\t'.join(map(str,row))+'\n')

if __name__=='__main__': certify_residues()
