"""Exact checks for the linear rank-two support tables (Python 3 / SymPy).

Matrix M represents the vector field phi(M) induced by x -> Mx.
Thus [phi(M),phi(N)] = -phi([M,N]).  All Poisson-cubic actions
below are D_M F = sum_i (Mx)_i dF/dx_i for traceless M.
"""
import sympy as S

x0, x1, x2, t = S.symbols('x0 x1 x2 t')
x = S.Matrix([x0, x1, x2])
mon = [x0**i*x1**j*x2**(3-i-j) for i in range(4) for j in range(4-i)]

def E(i, j):
    M = S.zeros(3)
    M[i,j] = 1
    return M

def act(M, f):
    return S.expand(sum((M*x)[i]*S.diff(f, x[i]) for i in range(3)))

def wedge(M, N):
    # This determinant is the cubic representing phi(M) wedge phi(N).
    return S.expand(S.det(S.Matrix.hstack(x, M*x, N*x)))

def coeff(f):
    f = S.Poly(S.expand(f), *x)
    return S.Matrix([f.coeff_monomial(m) for m in mon])

def check(name, M, N, particulars, invariants, expected_b):
    """particulars=(b1,b2,F); verify and span all (F,b1,b2)."""
    w = wedge(M,N)
    assert w != 0, name
    columns = []
    for b1,b2,f in particulars:
        assert S.expand(act(M,f)-b1*w) == 0, (name,'first')
        assert S.expand(act(N,f)-b2*w) == 0, (name,'second')
        columns.append(coeff(f).col_join(S.Matrix([b1,b2])))
    for f in invariants:
        assert act(M,f) == act(N,f) == 0, (name,'invariant')
        columns.append(coeff(f).col_join(S.zeros(2,1)))
    AM = S.Matrix.hstack(*(coeff(act(M,m)) for m in mon))
    AN = S.Matrix.hstack(*(coeff(act(N,m)) for m in mon))
    matrix = AM.row_join(-coeff(w)).row_join(S.zeros(10,1)).col_join(
        AN.row_join(S.zeros(10,1)).row_join(-coeff(w)))
    span = S.Matrix.hstack(*columns) if columns else S.zeros(12,0)
    assert matrix*span == S.zeros(20,len(columns)), name
    assert span.rank() == 12-matrix.rank(), (name,'incomplete span')
    assert span[10:12,:].rank() == expected_b, name
    print(name, 'solution dimension', span.cols, 'rhs dimension', expected_b, flush=True)

# Abelian supports, all noncollinear.
M,N = S.diag(1,-1,0),S.diag(0,1,-1)
w = wedge(M,N)
check('Cartan',M,N,[],[w],0)
M,N = S.diag(1,1,-2),E(0,1)
w = wedge(M,N)
Q = -3*x0*x1*x2
check('mixed centralizer',M,N,[(0,1,Q)],[w],1)
M,N = E(0,1)+E(1,2),E(0,2)
w = wedge(M,N)
check('regular nilpotent centralizer',M,N,
      [(1,0,-x1*x2**2),(0,1,-x0*x2**2+x1**2*x2/2)],[w],2)
M,N = E(0,1),E(2,1)
w = wedge(M,N)
check('common kernel radical',M,N,
      [(1,0,-x0*x1**2),(0,1,-x1**2*x2)],[w],2)

# Affine supports: M=-H, N=N, so [phi(M),phi(N)]=phi(N).
H,N = S.diag(1,0,-1),E(0,1)+E(1,2)
M = -H
w = wedge(M,N)
Q = x1**3-2*x0*x1*x2
assert N* M-M*N == N
check('principal affine',M,N,[(1,0,w),(0,1,Q)],[],2)

H,N = S.diag(t+1,t,-2*t-1),E(0,1)
M = -H
w = wedge(M,N)
Q = (3*t+1)*x0*x1*x2
check('rank-one affine generic',M,N,[(1,0,w),(0,1,Q)],[],2)
for value,invariant in [(S.Rational(0),x1**3),
                        (S.Rational(-1,2),x2**3),
                        (S.Rational(-2,3),x1*x2**2)]:
    MM = M.subs(t,value)
    ww,qq = w.subs(t,value),Q.subs(t,value)
    check('rank-one affine t='+str(value),MM,N,
          [(1,0,ww),(0,1,qq)],[invariant],2)

H = S.diag(S.Rational(1,3),S.Rational(-2,3),S.Rational(1,3))+E(0,2)
M,N = -H,E(0,1)
w = wedge(M,N)
check('rank-one affine upper Jordan',M,N,[(1,0,w)],[x1*x2**2],1)
H = S.diag(S.Rational(2,3),S.Rational(-1,3),S.Rational(-1,3))+E(2,1)
M,N = -H,E(0,1)
w = wedge(M,N)
check('rank-one affine lower Jordan',M,N,
      [(1,0,w),(0,1,-x0*x1**2)],[],2)

# Pointwise-collinear supports and their full invariant cubic spaces.
for name,M,N,basis in [
    ('collinear abelian',E(0,1),E(0,2),[x1**i*x2**(3-i) for i in range(4)]),
    ('collinear affine',-S.diag(S.Rational(2,3),S.Rational(-1,3),S.Rational(-1,3)),E(0,1),[])
]:
    assert wedge(M,N) == 0
    matrix = S.Matrix.hstack(*(coeff(act(M,m)) for m in mon)).col_join(
             S.Matrix.hstack(*(coeff(act(N,m)) for m in mon)))
    assert 10-matrix.rank() == len(basis)
    assert all(act(M,f)==act(N,f)==0 for f in basis)
    print(name, 'invariant dimension',len(basis),flush=True)

print('All exact support-table checks passed.')


# Exact resonance operators for the conic-line models.
"""Exact kernels of L_V B + lambda h wedge V for two conic-line cubics."""
import sympy as S
from itertools import combinations
a,b,lam=S.symbols('a b lam');xyz=(a,b)
def unit(i,j):
 M=S.zeros(3);M[i,j]=1;return M
inds=[(2,2),(1,1),(1,0),(2,0),(0,1),(2,1),(0,2),(1,2)]
F=[unit(*ij)-S.trace(unit(*ij))*S.eye(3)/3 for ij in inds]
def vf(M):
 x=S.Matrix([1,a,b]);u=M*x
 return S.Matrix([u[1]-a*u[0],u[2]-b*u[0]])
V=[vf(M) for M in F]
def act(u,f):return S.expand(u[0]*S.diff(f,a)+u[1]*S.diff(f,b)-(S.diff(u[0],a)+S.diff(u[1],b))*f)
def wedge(u,v):return S.det(S.Matrix.hstack(u,v))
def coeffmat(ps):
 ds=[S.Poly(p,*xyz).as_dict() for p in ps];ms=sorted(set().union(*(d.keys() for d in ds)))
 return S.Matrix([[d.get(m,0) for d in ds] for m in ms])
def coords(M):
 M=M-M[0,0]*S.eye(3)
 return S.Matrix([M[i,j] for i,j in inds])
for name,f,H in [('conic_secant',a*(2*b-a*a),S.diag(1,0,-1)),('conic_tangent',b*(2*b-a*a),unit(0,1)+unit(1,2))]:
 h=vf(H);assert act(h,f)==0
 M=coeffmat([act(v,f)+lam*wedge(h,v) for v in V])
 generic=M.nullspace();assert len(generic)==1
 print(name,'generic nullity',len(generic),flush=True)
 _,cols=M.rref();_,rows=M[:,list(cols)].T.rref()
 poly=S.factor(M.extract(rows,cols).det())
 print('minor',poly,flush=True)
 roots=S.solve(poly,lam)
 for L in roots:
  MM=M.subs(lam,L);NS=MM.nullspace()
  assert len(NS)==({-1:3,2:5}.get(L,1)), (name,L,'unexpected nullity')
  if name=='conic_secant' and L in (-1,2):
   expected=([H,unit(1,0)+unit(2,1),unit(0,1)+unit(1,2)] if L==-1 else
             [H,unit(2,0),unit(0,1),unit(2,1),unit(0,2)])
   span=S.Matrix.hstack(*(coords(mat) for mat in expected))
   assert span.rank()==len(NS)
   assert MM*span==S.zeros(MM.rows,len(expected))
  print('lambda',L,'nullity',len(NS),flush=True)
print('Conic-line resonance kernels verified.')
