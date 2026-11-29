import sympy as s
from itertools import combinations
from math import lcm
T2=s.Matrix([[10,4,1],[7,1,7],[3,12,0]]); W=s.diag(21,12,7); C=8064
v=s.Matrix([1,-7,9]); u=s.Matrix([8,-7,-12]); one=s.ones(3,1)
W6=s.diag(W,W); T=s.diag(T2,T2); I=s.eye(6)
def den(M): return lcm(*[int(x.q) for x in M])
def minors(M,d): return [M.extract(list(i),list(j)).det() for i in combinations(range(M.rows),d) for j in combinations(range(M.cols),d)]
X=s.Matrix.vstack(v,v); X2=s.Matrix.vstack(s.Matrix.hstack(v,u),s.Matrix.hstack(v,u))
for d,F in [(1,X),(2,X2)]:
    G=F.T*W6*F; P=F*G.inv()*F.T*W6
    if d==1: B=s.Matrix([[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[1,-4,3,4,-3],[0,0,0,1,0],[0,0,0,0,1]])
    else: B=s.Matrix.vstack(s.Matrix.hstack(s.eye(3),s.zeros(3,1)),s.Matrix.hstack(s.eye(3),one))
    anti=s.Matrix.vstack(F[:3,:],-F[:3,:]); assert anti.T*W6*B==s.zeros(d,B.cols)
    M=W6*P; N=M*B
    print(d,"proj",den(P),den(P*B),"minors",den(s.Matrix(minors(M,d))),den(s.Matrix(minors(N,d))))
A=T-15*I; print("A on Z2 eig", [(A*s.Matrix.vstack(z,z))[0]/z[0] for z in (v,u)])
