"""Exact homogeneous identities for the conic-log normal forms.

Run with Python 3 + SymPy.  This is independent of the 84-coordinate model.
The matrix convention is [v_M,v_N]=-v_[M,N].
"""
import sympy as s

y0, y1, y2, r, q, w = s.symbols('y0 y1 y2 r q w')
y = s.Matrix([y0, y1, y2])
Y = (y0, y1, y2)
Z = s.zeros(3)


def E(i, j):
    m = s.zeros(3)
    m[i, j] = 1
    return m


def bracket(m, n):
    return m*n-n*m


def action(m, b):
    return s.expand(sum((m*y)[i]*s.diff(b, Y[i]) for i in range(3)))


def beta(m, n):
    return s.expand(s.Matrix.hstack(y, m*y, n*y).det())


def verify(name, m, n, p, b):
    for mat in (bracket(m,n)+n/2, bracket(m,p)+p/2, bracket(n,p)):
        assert all(s.expand(v)==0 for v in mat), name
    for f in (action(m,b)+2*beta(n,p), action(n,b)+beta(m,n),
              action(p,b)-beta(m,p)):
        assert s.expand(f)==0, (name,f)
    print(name, 'verified')


diag = lambda *v: s.diag(*(s.Rational(x) if not hasattr(x,'free_symbols') else x for x in v))
M = s.diag(r-s.Rational(1,2),r,s.Rational(1,2)-2*r)
N = E(0,1)
base = (3*r-s.Rational(1,2))*y0*y1*y2
verify('minimal diagonal, all r',M,N,Z,base)
for rr,extra in [(0,y1**3),(s.Rational(1,4),y2**3),(s.Rational(1,3),y1*y2**2)]:
    verify('minimal extra r='+str(rr),M.subs(r,rr),N,Z,base.subs(r,rr)+q*extra)

verify('minimal Jordan r=1/6',M.subs(r,s.Rational(1,6))+w*E(2,1),N,Z,-w*y0*y1**2)
verify('principal',s.diag(-s.Rational(1,2),0,s.Rational(1,2)),E(0,1)+E(1,2),Z,
       y0*y1*y2-y1**3/2)
verify('independent common kernel',s.diag(-s.Rational(1,6),s.Rational(1,3),-s.Rational(1,6)),
       E(0,1),E(2,1),y0*y1*y2/2+2*y1**3)
verify('independent common image (rank two)',s.diag(-s.Rational(1,3),s.Rational(1,6),s.Rational(1,6)),
       E(0,1),E(0,2),0)

# Exhaustiveness of B in the diagonal minimal branch: particular solution
# plus all degree-three monomials killed by E01 and of M-weight zero.
ker = []
for j in range(4):
    mon = y1**j*y2**(3-j)
    weight = s.cancel(action(M,mon)/mon)
    roots = s.solve(weight,r)
    if roots:
        ker.extend((rr,mon) for rr in roots)
assert set(ker)=={(s.Integer(0),y1**3),(s.Rational(1,4),y2**3),(s.Rational(1,3),y1*y2**2)}
print('all exceptional diagonal weights verified')

# Principal and two independent minimal cases: all ten cubic coefficients.
mons=[y0**i*y1**j*y2**(3-i-j) for i in range(4) for j in range(4-i)]
coeff=s.symbols('b0:10')
B=sum(c*m for c,m in zip(coeff,mons))
cases=[
 ('principal',s.diag(-s.Rational(1,2),0,s.Rational(1,2)),E(0,1)+E(1,2),Z),
 ('kernel',s.diag(-s.Rational(1,6),s.Rational(1,3),-s.Rational(1,6)),E(0,1),E(2,1)),
 ('image',s.diag(-s.Rational(1,3),s.Rational(1,6),s.Rational(1,6)),E(0,1),E(0,2)),
]
for name,m,n,p in cases:
    equations=[]
    for expr in (action(m,B)+2*beta(n,p),action(n,B)+beta(m,n),action(p,B)-beta(m,p)):
        equations.extend(s.Poly(expr,*Y).coeffs())
    sol=s.linsolve(equations,coeff)
    assert len(sol)==1
    assert all(not z.free_symbols for z in next(iter(sol)))
    print(name,'unique cubic solution verified')

# Exact projective identification of the r=1/4 exceptional orbit.
u,v,z,h=s.symbols('u v z h')
a,b,c,d,t=s.symbols('a b c d t')

def bivector(values):
    p=s.zeros(4)
    for (i,j),f in values.items():
        p[i,j]=f
        p[j,i]=-f
    return p

P=bivector({(0,1):u*v-1,(2,3):1-4*z*h,(0,2):u*z+2*v*z*z,
            (0,3):-u*h+v*(2*z*h-1),(1,2):-v*z,(1,3):v*h})
T=s.Matrix([2*h,2*z,-v/(4*u),1/(4*u)])
J=T.jacobian((u,v,z,h))
out=(J*P*J.T/4).subs({u:1/(4*d),v:-c/d,z:b/2,h:a/2},simultaneous=True).applyfunc(s.cancel)
mf=s.Matrix([c/2,d/4]);nf=s.Matrix([-c*c,-c*d])
Uf=-a*mf-(2-a*b)*nf;Vf=b*mf+b*b*nf
want=bivector({(0,1):a*b-1,(2,3):c*d/4+d**3,(0,2):Uf[0],(0,3):Uf[1],(1,2):Vf[0],(1,3):Vf[1]})
assert all(s.expand(x)==0 for x in out-want)
print('r=1/4: exact exchanged A_MP orbit identification verified')

# The r=0 exceptional orbit is a boundary of the exchanged B component.
mf=s.Matrix([c/2,d]);Uf=-a*mf-(2-a*b)*nf;Vf=b*mf+b*b*nf
P=bivector({(0,1):2*(a*b-1),(2,3):-c*d+2*c**3,(0,2):2*Uf[0],
            (0,3):2*Uf[1]+t*(2*b*c-1),(1,2):2*Vf[0],(1,3):2*Vf[1]})
from itertools import combinations
var=(a,b,c,d)
for i,j,k in combinations(range(4),3):
    expr=sum(P[i,l]*s.diff(P[j,k],var[l])+P[j,l]*s.diff(P[k,i],var[l])+
             P[k,l]*s.diff(P[i,j],var[l]) for l in range(4))
    assert s.expand(expr)==0
T=s.Matrix([d/c,1/(2*c),b,-a/2]);A,B,C,D=s.symbols('A B C D')
J=T.jacobian(var)
out=(-J*P.subs(t,1)*J.T).subs({a:-2*D,b:C,c:1/(2*B),d:A/(2*B)},simultaneous=True).applyfunc(s.cancel)
want=bivector({(0,1):A*B-1,(2,3):1+2*C*D,(0,2):A*C,
                (0,3):-A*D+B-C,(1,2):-B*C+C*C,(1,3):B*D+1+C*D})
assert all(s.expand(x)==0 for x in out-want)
print('r=0: universal Jacobi curve and exact exchanged B identification verified')


# Exact universal degree-four gauge; no parameter specialization.

def verify_borel_rational_gauge():
    a, b, t, x0, x1, x2 = s.symbols('a b t x0 x1 x2')
    f = a*b-1
    H = s.diag(0, 1, -1)
    R, S, T = (s.zeros(3) for _ in range(3))
    R[2, 0] = 1
    S[2, 1] = 1
    T[0, 1] = -1
    U, V = a*H+b*R-t*S, -b*H+t*(R+T)
    K = -t*t*a*a/2+t*a*b*b/2-t*b
    N0 = s.Matrix([[1, -t*a/f, 0], [0, 1/f, 0],
                   [t*a-b*b/2, K/f, f]])
    assert s.factor(N0.det()) == 1
    assert (s.diff(N0, a)-N0*V/f).applyfunc(s.cancel) == s.zeros(3)
    assert (s.diff(N0, b)+N0*U/f).applyfunc(s.cancel) == s.zeros(3)

    Cx = x1*x2-x0*x0
    N = s.Matrix([
        [x0*x0*Cx, -t*x1*x0**3, 0],
        [0, x0**4, 0],
        [Cx*(t*x1*x0-x2*x2/2),
         -t*t*x1*x1*x0*x0/2+t*x1*x2*x2*x0/2-t*x2*x0**3, Cx*Cx]])
    assert s.expand(N.det()-x0**6*Cx**3) == 0
    assert (N.subs({x0: 1, x1: a, x2: b})-f*N0).applyfunc(s.cancel) == s.zeros(3)
    assert s.gcd(N[1, 1], N[2, 2]) == 1
    assert all(sum(e) == 4 for entry in N if entry != 0
               for e in s.Poly(entry, x0, x1, x2).monoms())
    print('Borel family: rational Maurer--Cartan gauge, primitive degree 4, '
          'and det N=x0^6 Cx^3: exact PASS.')


if __name__ == '__main__':
    verify_borel_rational_gauge()


# The principal-principal pencil used in the secant logarithmic membership.
def verify_principal_pencil():
    import check_product as sparse
    x,y=sparse.VX,sparse.VY
    hx=sparse.vector_sum([(-1,x[0]),(-2,x[1])])
    ex=sparse.vector_sum([(1,x[2]),(1,x[5])])
    hy=sparse.vector_sum([(-1,y[0]),(-2,y[1])])
    ey=sparse.vector_sum([(1,y[2]),(1,y[5])])
    def multiply(pol,obj):
        return {key:sparse.mul(pol,value) for key,value in obj.items()}
    cpp=sparse.sum_objects([(1,multiply(sparse.variable(0),sparse.wedge(hx,ex))),
                           (-1,multiply(sparse.variable(2),sparse.wedge(hy,ey))),
                           (1,sparse.wedge(hx,hy))])
    dd=sparse.wedge(ex,ey)
    aff=sparse.wedge(sparse.vector_sum([(1,hx),(1,hy)]),sparse.vector_sum([(1,ex),(1,ey)]))
    generator=sparse.vector_sum([(1,ex),(-1,ey)])
    assert not sparse.jacobi(cpp) and not sparse.jacobi(dd)
    assert not sparse.jacobi_derivative(cpp,dd)
    assert sparse.lie_derivative(generator,cpp)==aff
    assert sparse.lie_derivative(generator,aff)==sparse.sum_objects([(-2,dd)])
    assert not sparse.lie_derivative(generator,dd)
    print('principal-principal pencil and exponential identities verified')

verify_principal_pencil()
