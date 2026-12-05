"""Exact rank-four support classification for Fl(3). Python 3 + SymPy."""
from itertools import combinations, product
from functools import lru_cache
import sympy as S
a,b,c=S.symbols('a b c'); xyz=(a,b,c)
f=[b,a*c,c,S.Integer(1),-a*b-a*a*c,a,-b*b-a*b*c,b*c]
@lru_cache(None)
def L(I):
    if len(set(I))<4: return S.Integer(0)
    if tuple(sorted(I))!=I:
        return (-1)**sum(I[i]>I[j] for i in range(4) for j in range(i+1,4))*L(tuple(sorted(I)))
    return S.expand(S.det(S.Matrix([[f[i],*(S.diff(f[i],v) for v in xyz)] for i in I])))
def coeffmat(polys):
    ds=[S.Poly(p,*xyz).as_dict() for p in polys]
    ks=sorted(set().union(*(d.keys() for d in ds)))
    return S.Matrix([[d.get(k,0) for d in ds] for k in ks]) if ks else S.zeros(0,len(polys))
roots=range(2,8); B=S.eye(8)
assert all(L(I)!=0 for I in combinations(roots,4))
I2=[I for I in combinations(roots,2) if L((0,1,*I))==0]
assert I2==[(2,4),(3,6),(5,7)]
I1={}
for I in combinations(roots,3):
    N=coeffmat([L((0,*I)),L((1,*I))]).nullspace()
    if N:
        assert len(N)==1
        I1[I]=tuple(N[0])
assert I1=={(2,3,5):(0,1),(2,3,7):(1,0),(2,6,7):(1,1),(3,4,5):(1,1),(4,5,6):(1,0),(4,6,7):(0,1)}
# The nine fixed points equal the images of the nine coordinate rectangles.
inds=[(2,2),(1,1),(1,0),(2,0),(0,1),(2,1),(0,2),(1,2)]
def unit(i,j):
    m=S.zeros(3);m[i,j]=1;return m
def coords(M):
    M=M-M[0,0]*S.eye(3)
    return S.Matrix([M[i,j] for i,j in inds])
def key(E):
    R,_=E.T.rref();return tuple(R)
rect={key(S.Matrix.hstack(*(coords(unit(i,j)) for i in rows for j in cols))) for rows in combinations(range(3),2) for cols in combinations(range(3),2)}
planes=[]
for I in I2:
    planes.append(([B[:,0],B[:,1],*[B[:,i] for i in I]],[B[:,i] for i in roots if i not in I]))
for I,(u,v) in I1.items():
    planes.append(([u*B[:,0]+v*B[:,1],*[B[:,i] for i in I]], [B[:,0] if v else B[:,1],*[B[:,i] for i in roots if i not in I]]))
assert len(rect)==9 and {key(S.Matrix.hstack(*E)) for E,C in planes}==rect
def Lvec(vs):
    return S.expand(sum(S.prod(v[i] for v,i in zip(vs,K))*L(K) for K in product(*[[i for i in range(8) if v[i]] for v in vs])))
for E,C in planes:
    assert S.Matrix.hstack(*E,*C).det()!=0
    assert Lvec(E)==0
    J=coeffmat([Lvec(E[:k]+[v]+E[k+1:]) for k in range(4) for v in C])
    assert J.rank()==12
print('support fixed points:',len(planes),'all tangent dimensions:',[4]*len(planes))
print('fixed points equal all coordinate rectangles')
# Differential of the rectangle map: vary each row and column independently.
for rows in combinations(range(3),2):
    for cols in combinations(range(3),2):
        r=next(i for i in range(3) if i not in rows)
        s=next(j for j in range(3) if j not in cols)
        E=S.Matrix.hstack(*(coords(unit(i,j)) for i in rows for j in cols))
        Q=S.Matrix.hstack(*E.T.nullspace()).T
        ds=[]
        for i0 in rows:
            ds.append(S.Matrix.hstack(*(Q*coords(unit(r,j)) if i==i0 else S.zeros(4,1) for i in rows for j in cols)))
        for j0 in cols:
            ds.append(S.Matrix.hstack(*(Q*coords(unit(i,s)) if j==j0 else S.zeros(4,1) for i in rows for j in cols)))
        assert S.Matrix.hstack(*(d.reshape(16,1) for d in ds)).rank()==4
print('rectangle differential rank 4 at all 9 fixed points')
