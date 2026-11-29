import itertools, numpy as np
w=(1+1j*np.sqrt(7))/2
els=[a+b*w for a in range(-2,3) for b in range(-2,3)]
found=[]
for a,b,c in itertools.product(els,repeat=3):
    G=np.array([[2,a,b],[np.conj(a),2,c],[np.conj(b),np.conj(c),2]])
    d=np.linalg.det(G).real
    if abs(d-1)<1e-9 and np.all(np.linalg.eigvalsh(G)>0):
        found.append((a,b,c)); 
        if len(found)>3: break
for f in found: print(f)
