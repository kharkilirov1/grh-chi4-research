#!/usr/bin/env python3
import ctypes,json,time
from pathlib import Path
import numpy as np
import sign_test as st

H=Path(__file__).resolve().parent
st.LIB.direct_cot_pairings.argtypes=[ctypes.c_int64,ctypes.c_int64,st.P,st.P,st.P,ctypes.c_int]
out=[]
for k in range(3,9):
    start=time.monotonic();n,c,states,_=st.load_increment(k)
    j=json.loads((H/f'sign_test_k{k:02d}.json').read_text())
    rows=j['rows'];window=[r for r in rows if r['in_window']]
    strongest=min(window,key=lambda r:np.longdouble(r['mu_chi4_e']))
    smallest=min(window,key=lambda r:abs(np.longdouble(r['e'])))
    ds=np.array(sorted(set([1,3,strongest['d'],smallest['d']])),dtype=np.int64)
    values=np.zeros(len(ds),dtype=np.longdouble)
    st.LIB.direct_cot_pairings(n,len(ds),st.ptr(ds),st.ptr(c),st.ptr(values),2)
    comparison=[]
    for d,val in zip(ds,values):
        row=next(r for r in rows if r['d']==d)
        comparison.append({'d':int(d),'direct_finite_cotangent':st.fmt(val),
            'periodic_primitive_method':row['raw_e'],'absolute_difference':st.fmt(abs(val-np.longdouble(row['raw_e'])))})
    result={'k':k,'N':n//2,'status':'вычислено; independent complete finite cotangent integrals',
            'grh_proved':False,'comparisons':comparison,'seconds':time.monotonic()-start}
    out.append(result)
    (H/'INDEPENDENT_PAIRING_CHECK.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(result,ensure_ascii=False),flush=True)

# Independently test the sieve by trial division, through the largest requested D.
mu=st.mobius(16*768)
for d in range(1,len(mu)):
    rem=d;sign=1;p=2
    while p*p<=rem:
        if rem%p==0:
            rem//=p;sign=-sign
            if rem%p==0:sign=0;break
        p+=1
    if sign and rem>1:sign=-sign
    assert sign==mu[d],(d,sign,mu[d])
print('PASS independent trial-factorization Mobius sieve check',flush=True)
