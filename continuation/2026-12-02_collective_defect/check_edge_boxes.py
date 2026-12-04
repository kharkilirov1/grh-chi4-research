"""True arithmetic at the physical right edge; Arb checks for two fixed box lengths."""
from math import isqrt
from flint import arb, acb, ctx


def chi(n):
    return (0,1,0,-1)[n%4]


def main():
    ctx.prec=180
    d=arb(100).log()
    T=d+3*d.log()
    Z=(T+1).exp()
    N=int(float(Z))
    assert Z>N and Z<N+1
    mu=[1]*(N+1)
    primes=bytearray([1])*(N+1)
    for p in range(2,N+1):
        if primes[p]:
            for j in range(p,N+1,p):
                mu[j]=-mu[j]
                if j>p: primes[j]=0
            for j in range(p*p,N+1,p*p): mu[j]=0
    u=arb(1)/8
    lo=(T+u).exp(); hi=(T+u+1/d).exp()
    candidates=[a for a in range(int(float(lo))-1,int(float(hi))+2)
                if a>lo and a<hi and mu[a] and chi(a)==-1]
    selected=set(candidates[:12])
    assert len(selected)==12 and all(3*a>Z and isqrt(a)**2!=a for a in selected)
    def conv(S):
        table=[0]*(N+1)
        for a in range(1,N+1,2):
            w=mu[a]**2*chi(a)*(-1 if a in S else 1)
            if w:
                for j in range(1,N//a+1,2):
                    table[j*a]+=w*mu[j]*chi(j)
        return table
    no,yes=conv(set()),conv(selected)
    assert all(no[n]==(mu[isqrt(n)] if n%2 and isqrt(n)**2==n else 0)
               for n in range(1,N+1))
    assert [n for n in range(1,N+1) if no[n]!=yes[n]]==sorted(selected)
    assert all(yes[a]-no[a]==2 for a in selected)
    W=sum(2/arb(a).sqrt() for a in selected)
    delta=sum((abs(yes[n])-abs(no[n]))/arb(n).sqrt()
              for n in range(101,N+1) if yes[n]!=no[n])
    assert (delta-W).contains(0) and W>0
    # Move the change to a fixed interior odd squarefree source; 3a now visible.
    front=next(a for a in range(130,151) if chi(a)==-1 and mu[a] and a%3)
    bad=conv({front})
    assert bad[3*front]!=no[3*front]
    print(f'edge: X=100, floor(Z)={N}, {len(candidates)} true candidate rows, '
          f'12 changes -> exactly 12 altered output coefficients; excess={W}; '
          f'front control has an additional coefficient at 3*{front}.')
    # Fourier convention for the interpolation q_n. Lattice root of box a,
    # true compensated value at box b, and false orientation.
    pi=arb.pi(); a=arb(1)/4; b=arb(2).sqrt()/4
    wrong=0
    for k in range(1,129):
        xi=2*pi*k/a
        z=acb(0,-b*xi)
        sym=(1-z.exp())/acb(0,b*xi)
        q=acb(0,b*xi)/(1-z.exp())
        assert (sym*q-1).contains(0)
        assert abs(q)< 100*k*k
        wrong+=int(not (sym.conjugate()*q-1).contains(0))
    assert wrong==128
    print('boxes: 128 nonzero true sqrt(2)-nodes; q_n B_b(xi_n)=1 in Arb, '
          'reverse orientation fails on all 128. Rational null a:b=2:3 '
          'shares the nonzero Fourier zero n=2 (analytically).')


if __name__=='__main__':
    main()
