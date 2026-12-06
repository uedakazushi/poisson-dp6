"""Exact certificate for the principal affine component of Pois(Fl(3)).

Python 3 + SymPy. All coordinates use the ordered basis in the manuscript,
with indices starting at zero. No numerical tolerance is used.
"""
from itertools import combinations
import sympy as S

a, b, c = S.symbols('a b c')
xyz = (a, b, c)
f = [b, a*c, c, S.Integer(1), -a*b-a*a*c, a, -b*b-a*b*c, b*c]
pairs = list(combinations(range(8), 2))
inds = [(2,2), (1,1), (1,0), (2,0), (0,1), (2,1), (0,2), (1,2)]

def unit(i, j):
    m = S.zeros(3); m[i,j] = 1
    return m

def coords(m):
    m = m-m[0,0]*S.eye(3)
    return S.Matrix([m[i,j] for i,j in inds])

def grad(t):
    return S.Matrix([S.diff(t, x) for x in xyz])

def curl(v):
    return S.Matrix([S.diff(v[2],b)-S.diff(v[1],c),
                     S.diff(v[0],c)-S.diff(v[2],a),
                     S.diff(v[1],a)-S.diff(v[0],b)])

def coeffmat(polys):
    ds = [S.Poly(p, *xyz).as_dict() for p in polys]
    ks = sorted(set().union(*(d.keys() for d in ds)))
    return S.Matrix([[d.get(k,0) for d in ds] for k in ks])

def wedge(u, v):
    return S.Matrix([u[i]*v[j]-u[j]*v[i] for i,j in pairs])

def fundamental(m):
    x = S.Matrix([1,a,b]); y = S.Matrix([[-b-a*c,c,1]])
    mx = m*x; ym = y*m
    return S.Matrix([mx[1]-a*mx[0], mx[2]-b*mx[0], -ym[1]+c*ym[2]])

G = [(f[i]*grad(f[j])-f[j]*grad(f[i])).applyfunc(S.expand) for i,j in pairs]
coefficients = {(0,4):3, (0,7):3, (1,7):3, (2,6):1, (5,6):-1}
eta = S.Matrix([coefficients.get(p,0) for p in pairs])
w = sum((q*g for q,g in zip(eta,G)), S.zeros(3,1)).applyfunc(S.expand)
A = S.diag(1,0,-1); N = unit(0,1)+unit(1,2)
assert A*N-N*A == N
assert w == 2*fundamental(A).cross(fundamental(N)).applyfunc(S.expand)
assert S.expand(w.dot(curl(w))) == 0

skew = S.zeros(8)
for q,(i,j) in zip(eta,pairs):
    skew[i,j] = q; skew[j,i] = -q
assert skew.rank() == 6
F = [unit(*ij)-S.trace(unit(*ij))*S.eye(3)/3 for ij in inds]
metric = S.Matrix([[S.trace(x*y) for y in F] for x in F])
K = S.Matrix.hstack(coords(N),coords(N*N))
assert (skew*metric*K).is_zero_matrix and K.rank() == 2
assert N*N != S.zeros(3) and N**3 == S.zeros(3)

J = coeffmat([S.expand(w.dot(curl(g))+g.dot(curl(w))) for g in G])
base = S.eye(8)
gens = [unit(i,j) for i in range(3) for j in range(3) if i!=j]
gens += [S.diag(1,-1,0), S.diag(0,1,-1)]
orbit = []
for h in gens:
    d = S.Matrix.hstack(*(coords(h*m-m*h) for m in F))
    orbit.append(sum((q*(wedge(d[:,i],base[:,j])+wedge(base[:,i],d[:,j]))
                      for q,(i,j) in zip(eta,pairs)), S.zeros(28,1)))
D = S.Matrix.hstack(*orbit)
assert J.rank() == 21 and D.rank() == 7
assert (J*D).is_zero_matrix
rowsJ = [0,1,2,3,4,5,6,7,8,9,11,12,13,14,15,16,18,22,23,24,26]
colsJ = [0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,17,18,19,20,23]
rowsD = [0,1,3,5,6,14,23]; colsD = [0,1,2,4,5,6,7]
assert J[rowsJ,colsJ].det()%101 == 41
assert D[rowsD,colsD].det()%101 == 85
assert D.nullspace() == [S.Matrix([1,0,0,1,0,0,0,0])]
print('affine: Gaussian rank 6; Jacobi rank 21; orbit rank 7')
print('minor residues modulo 101: 41, 85; kernel = <N,N^2>')


# Compare the action and Gaussian coordinates on all 28 basis elements.
V = [fundamental(m) for m in F]
action_forms = [V[i].cross(V[j]).applyfunc(S.expand) for i,j in pairs]
both = S.Matrix.vstack(*(coeffmat([g[k] for g in G]+[u[k] for u in action_forms])
                         for k in range(3)))
T = both[:,:28].gauss_jordan_solve(both[:,28:])[0]
bracket = S.Matrix.hstack(*(coords(F[i]*F[j]-F[j]*F[i]) for i,j in pairs))
assert T.rank() == 28 and bracket.rank() == 8
assert (T+S.eye(28))*(2*T-S.eye(28)) == S.zeros(28)
assert (T+S.eye(28)).rank() == 8 and (2*T-S.eye(28)).rank() == 20
assert (T+S.eye(28))*S.Matrix.hstack(*bracket.nullspace()) == S.zeros(28,20)
print('action comparison: isomorphism; commuting tensors map to their negatives')

# All noncommutative two-dimensional Lie algebras with rank-one nilpotent N.
t,v,z = S.symbols('t v z')
H = S.Matrix([[t+1,0,v],[0,t,0],[0,z,-2*t-1]])
N1 = unit(0,1)
assert H*N1-N1*H == N1
coeffs = {(0,4):3*(2*t+1)/2, (4,5):z, (4,6):v, (5,6):-S.Rational(1,2)}
gaussian = sum((q*G[pairs.index(p)] for p,q in coeffs.items()),S.zeros(3,1))
assert (gaussian-fundamental(H).cross(fundamental(N1))).applyfunc(S.expand) == S.zeros(3,1)
print('rank-one affine pairs: Gaussian support dimension at most four')
