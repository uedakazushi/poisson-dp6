"""Nonregular global tangent vector fields on Fl(3): exact QQ certificates.

For each of the two nonregular conjugacy types, restrict the Frobenius
equations to i_X(omega)=0.  The full Pfaffian belongs to that ideal.  All
but two six-by-six Pfaffians vanish on its reduced support.  The two
remaining support coordinates force the Gaussian kernel to be abelian.
The square certificates below are NOT assertions of reducedness.
"""
from itertools import combinations
import sympy as S

a,b,c = S.symbols('a b c')
xyz = (a,b,c)
f = [b,a*c,c,S.Integer(1),-a*b-a*a*c,a,-b*b-a*b*c,b*c]
pairs = list(combinations(range(8),2))

def grad(t):
    return S.Matrix([S.diff(t,v) for v in xyz])

def curl(v):
    return S.Matrix([S.diff(v[2],b)-S.diff(v[1],c),
                     S.diff(v[0],c)-S.diff(v[2],a),
                     S.diff(v[1],a)-S.diff(v[0],b)])

def gauss(s,t):
    return s*grad(t)-t*grad(s)

def coeffmat(ps):
    ds = [S.Poly(p,*xyz).as_dict() for p in ps]
    ks = sorted(set().union(*(d.keys() for d in ds)))
    return S.Matrix([[d.get(k,0) for d in ds] for k in ks])

def pfaff(m):
    if not m.rows:
        return S.Integer(1)
    return S.expand(sum((-1)**(j+1)*m[0,j]*pfaff(m.extract(
        [i for i in range(1,m.rows) if i!=j],
        [i for i in range(1,m.rows) if i!=j])) for j in range(1,m.rows)))

G = [gauss(f[i],f[j]) for i,j in pairs]
cases = [
    ('semisimple',S.Matrix([0,-3*b,-3*c]),
     {(0,1,2,3,4,5),(0,1,2,4,6,7)},set()),
    ('minimal nilpotent',S.Matrix([-a*a,-a*b,b+a*c]),
     {(0,1,3,4,5,6),(0,1,4,5,6,7)},
     {(0,3,4,5,6,7),(1,3,4,5,6,7)})]

for name,X,allowed,squared in cases:
    linear = coeffmat([S.expand(X.dot(g)) for g in G])
    N = S.Matrix.hstack(*linear.nullspace())
    assert N.cols == 12 and linear*N == S.zeros(linear.rows,12)
    z = S.symbols('z:12')
    vals = N*S.Matrix(z)
    M = S.zeros(8)
    for val,(i,j) in zip(vals,pairs):
        M[i,j] = val; M[j,i] = -val
    w = sum((val*g for val,g in zip(vals,G)),S.zeros(3,1))
    assert S.expand(X.dot(w)) == 0
    eq = S.Poly(S.expand(w.dot(curl(w))),*xyz).coeffs()
    eq = list(dict.fromkeys(S.Poly(q,*z,domain=S.QQ).monic().as_expr()
                            for q in eq if q))
    gb = S.groebner(eq,*z,order='grevlex',domain=S.QQ)
    assert gb.reduce(pfaff(M))[1] == 0
    for I in combinations(range(8),6):
        if I in allowed:
            continue
        p = pfaff(M.extract(I,I))
        r = gb.reduce(p)[1]
        if I in squared:
            assert gb.reduce(S.expand(r*r))[1] == 0
        else:
            assert r == 0
    print(name+': tangency space dimension 12; Pfaffian8 in I; '
          +str(28-len(allowed)-len(squared))+' Pfaffian6 coordinates in I; '
          +str(len(squared))+' further squares in I')

# With the trace pairing the six-basis indices left above have complements
# (6,7),(3,5) and (2,7),(2,3), respectively.  The relevant dual matrices
# are e^2=E01, e^3=E02, e^5=E12, e^6=E20, e^7=E21.
def unit(i,j):
    m=S.zeros(3);m[i,j]=1
    return m

u,v=S.symbols('u v')
k=unit(0,1)
l=u*unit(2,1)+v*unit(0,2)
assert k*l-l*k == S.zeros(3)
assert l*l == u*v*k
print('minimal nilpotent case: K=<E01,u E21+v E02> is abelian')
