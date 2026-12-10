"""Validate first 12 complex Jordan Mellin residues at two large logarithmic nodes.
Needs Python 3, mpmath. Root centers below are only starting guesses; interval
Rouche tests, the count through height 320 and a rigorous bound for the other
residues certify the final enclosures. Execute jordan_low_zeros.py for the
independent complete count / tail check.
"""
from math import comb
from mpmath import mp, iv
mp.dps=60
iv.dps=45
Q,Z=iv.mpf,iv.mpc
K=490
den=2**K
logs=[iv.log(Q(2*j+1)) for j in range(K)]
coeff=[]
cum=0
for j in range(K):
    cum+=comb(K,j)
    coeff.append((-1)**j*Q(den-cum)/den)
def poly(s,derivative=0):
    return sum(w*iv.exp(-s*l)*(-l)**derivative for w,l in zip(coeff,logs))
def beta(s): return mp.dirichlet(s,[0,1,0,-1])
def box(error):
    v=Q([-1,1])*error
    return Z(v,v)

# Centers of the first twelve certified low-zero disks, copied from the count certificate.
zero_starts=['6.0209489046975948', '10.2437703041665600', '12.9880980123124150', '16.3426071045872199', '18.2919931961235314', '21.4506113439834643', '23.2783765204595312', '25.7287564250887328', '28.3596343430253270', '29.6563840145931579', '32.5921865271171569', '34.1999575092131494']
nodes=(171274182148107,245749096836071)
u=[iv.sqrt(Q(n)) for n in nodes]
total=Q(0)
values=[Q(0) for _ in nodes]
radius=Q('1e-25')
tail=(1+Q(45)/Q('.39'))*iv.exp(iv.pi*45/2)/den
der2=K*iv.log(2*K)**2+200*tail
previous=Q(0)
for j,g in enumerate(zero_starts,1):
    root=mp.findroot(beta,mp.mpc(mp.mpf('0.5'),g))
    h0=Q(mp.nstr(root.imag,48))
    assert h0>previous+100*radius and h0<44
    previous=h0
    zw=Z(Q('.5'),h0)
    f0=abs(poly(zw))+tail
    f1=abs(poly(zw,1))-10*tail
    assert f0+der2*radius**2/2 < radius*f1
    assert abs(h0-Q(str(g)))+radius<Q('1e-9')
    h=h0+Q([-1,1])*radius
    rho=Z(Q('.5'),h)
    bp=poly(rho,1)+box(10*tail)
    assert abs(bp)>0
    bs=poly(3-rho)+box(tail)
    res=(Q(2)**((rho-1)/2))*(4/iv.pi)**(Q('2.5')-rho)*((rho-1)/2)
    res*=iv.gamma((4-rho)/2)*bs/bp
    if j==1:
        assert 2*abs(res)>Q('.52355')
        angle=iv.arg(res)
        indices=[]
        for endpoint, expected in [(10,18),(39000000,74744574)]:
            phase=endpoint*h+angle
            assert abs(iv.cos(phase))>Q('.11')
            loc=(phase-iv.pi/2)/iv.pi
            assert loc>expected and loc<expected+1
            indices.append(expected)
        print('center-count on [10,39000000]:',indices[1]-indices[0])
    total+=2*abs(res)
    for k,uu in enumerate(u): values[k]+=2*(res*iv.exp(Z(0,h*uu))).real
    print('root',j,'center',h0,'residue',res,flush=True)
tail_12=Q('0.000000001364045335') # jordan_low_zeros.py
print('twice sum of residue moduli, first 12:',total)
print('full upper on twice sum of residue moduli through 320:',total.b+tail_12)
assert total.b+tail_12 < Q('0.579290751627015')
for n,v in zip(nodes,values):
    print('n',n,'first twelve',v,'all zeros through T=320',v+Q([-1,1])*tail_12)
