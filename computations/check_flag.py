from itertools import combinations
import sympy as S
a,b,c=S.symbols('a b c'); xyz=(a,b,c)
f=[b,a*c,c,S.Integer(1),-a*b-a*a*c,a,-b*b-a*b*c,b*c]
def grad(t): return S.Matrix([S.diff(t,x) for x in xyz])
def curl(v): return S.Matrix([S.diff(v[2],b)-S.diff(v[1],c), S.diff(v[0],c)-S.diff(v[2],a), S.diff(v[1],a)-S.diff(v[0],b)])
def gauss(s,t): return (s*grad(t)-t*grad(s)).applyfunc(S.expand)
G=[gauss(f[i],f[j]) for i,j in combinations(range(8),2)]
def coeffmat(polys):
    ds=[S.Poly(p,*xyz).as_dict() for p in polys]; ks=sorted(set().union(*(d.keys() for d in ds))); return S.Matrix([[d.get(k,0) for d in ds] for k in ks])
M=S.Matrix.vstack(*(coeffmat([g[i] for g in G]) for i in range(3)))
print('Gaussian rank',M.rank()); assert M.rank()==28
s=sum(i*j for i,j in zip([1,2,3,4,5,6,7,8],f)); t=sum(i*j for i,j in zip([2,1,-1,3,0,2,4,-3],f)); w=gauss(s,t); cw=curl(w)
J=coeffmat([S.expand(w.dot(curl(g))+g.dot(cw)) for g in G]); print('pencil Jacobi rank',J.rank()); assert J.rank()==15
_,cols=J.rref(); _,rows=J[:,list(cols)].T.rref(); print('minor rows, columns:',rows,cols,'det mod101:',J[list(rows),list(cols)].det()%101)
# Full quadratic equation space rank, by polarization
K=coeffmat([S.expand(u.dot(curl(v))+v.dot(curl(u))) for i,u in enumerate(G) for v in G[i:]]); print('Jacobi quadratic rank',K.rank()); assert K.rank()==27
