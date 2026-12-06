"""Exact checks for the trivial-monodromy concurrent-lines classification.

The proof of geometric exhaustion reuses the complete primitive-row reduction
and 16-case linear elimination in check_product_unipotent_lines.py. This script
checks the previously unassigned 012 point against the universal determinantal
construction, both explicit normal forms, and the affine residue dependence
in the triangle-frame reduction. No formal-proof claim is made.
2026-12-07 / v0.25. Requires SymPy.
"""
import itertools
import sympy as s


def tf(M):
    return M-s.trace(M)*s.eye(3)/3


def eq0(expr):
    if isinstance(expr, s.MatrixBase):
        assert all(s.cancel(e)==0 for e in expr), expr
    else:
        assert s.cancel(expr)==0, s.factor(expr)


def vf(M):
    y=s.Matrix([1,c,d]); v=M*y
    return s.Matrix([v[1]-c*v[0],v[2]-d*v[0]])


def bivector(A,U,V,B):
    P=s.zeros(4);P[0,1]=A;P[0,2]=U[0];P[0,3]=U[1]
    P[1,2]=V[0];P[1,3]=V[1];P[2,3]=B
    for i,j in itertools.combinations(range(4),2):P[j,i]=-P[i,j]
    return P


def jacobi(P):
    for i,j,k in itertools.combinations(range(4),3):
        eq0(sum(P[i,l]*s.diff(P[j,k],z[l])+
                P[j,l]*s.diff(P[k,i],z[l])+
                P[k,l]*s.diff(P[i,j],z[l])for l in range(4)))


def pf(P):
    return s.factor(P[0,1]*P[2,3]-P[0,2]*P[1,3]+P[0,3]*P[1,2])


a,b,c,d,A,kappa=s.symbols('a b c d A kappa')
z=(a,b,c,d);f=b-a*a
D=s.Matrix([[1,0,0],[-b,b,-a],[0,-a,1]])
N=s.Matrix([[f,0,0],[b,1,a],[a*b,a,b]])
eq0(D.det()-f);eq0(D.adjugate()-N);eq0(N.det()-f*f)
U=vf(tf(D.diff(b)*N));V=vf(tf(-D.diff(a)*N))
eq0(U-s.Matrix([a*a+c+a*d,0]))
eq0(V-s.Matrix([a*b+a*c+b*d,b+c+a*d]))
for t in(a,b):eq0(tf(N.inv()*N.diff(t))+tf(D.diff(t)*D.inv()))
P=bivector(f,U,V,0);jacobi(P)
v=b+c+a*d
eq0(pf(P)-v*(f-v))
q=v/f;h=d+a*q
for e in(q,h):
    eq0(s.diff(e,a)-sum(V[i]*s.diff(e,(c,d)[i])for i in range(2))/f)
    eq0(s.diff(e,b)+sum(U[i]*s.diff(e,(c,d)[i])for i in range(2))/f)
print('012 point: exact linear determinant construction H_x; Jacobi, Pfaffian, rational horizontal coordinates PASS.')

U=s.Matrix([0,d]);V=s.Matrix([kappa*c*d,2*a*d+kappa*d*d])
P=bivector(f,U,V,A*c*c*d);jacobi(P)
eq0(pf(P)-c*d*(A*f*c+kappa*d))
weights=[1,1,A,kappa]
sub={a:a,b:b,c:c/A,d:d/kappa}
P1=P.subs({A:1,kappa:1},simultaneous=True)
for i,j in itertools.combinations(range(4),2):
    eq0(weights[i]*weights[j]*P[i,j].subs(sub,simultaneous=True)-P1[i,j])
print('Trivial tangent W intersection: universal Jacobi, Pfaffian, two-parameter orbit normalization PASS.')

# General affine residue dependence is a wedge identity; all vector entries
# and both residue parameters remain independent symbols.
u0,u1,v0,v1,h0,h1,j0,j1,fa,fb,r,t=s.symbols('u0 u1 v0 v1 h0 h1 j0 j1 fa fb r t')
U0=s.Matrix([u0,u1]);V0=s.Matrix([v0,v1]);K=r*s.Matrix([h0,h1])+t*s.Matrix([j0,j1])
wedge=lambda u,v:u[0]*v[1]-u[1]*v[0]
value=s.expand(wedge(U0-fb*K,V0+fa*K))
assert s.Poly(value,r,t).total_degree()<=1
expected=wedge(U0,V0)+fa*wedge(U0,K)-fb*wedge(K,V0)
eq0(value-expected)
print('Triangle frame: complete mixed determinant is affine in both independent residue differences PASS.')

x0,x1,x2=s.symbols('x0 x1 x2')
Dh=s.Matrix([[x0,0,0],[-x2,x2,-x1],[0,-x1,x0]])
eq0(Dh.det()-x0*(x0*x2-x1*x1))
print('Concurrent normal forms and triangle-frame identities verified exactly over QQ and its rational function fields.')

# Residue equality at L for row degrees (0,1,2) has the plus sign:
# -2*r1 = -2-2*r3, so r1-r3 = 1. The affine block parameter is -1.
r1,r3=s.symbols('r1 r3')
assert s.solve(-2*r1+2+2*r3,r1)==[r3+1]
qa=s.symbols('q0:6');qs=s.Matrix([qa[0]+qa[1]*a+qa[2]*b,qa[3]+qa[4]*a+qa[5]*b])
for name,ff,MM in [('secant',a*b-1,s.Matrix([[a,1],[1,b]])),
                   ('tangent',b-a*a,s.Matrix([[b,a],[a,1]]))]:
    # Every affine center gives a genuinely linear determinant matrix.
    DD=s.zeros(3);DD[0,0]=1;DD[1:3,0]=-qs;DD[1:3,1:3]=MM.adjugate()
    eq0(DD.det()-ff)
    NN=DD.adjugate()
    eq0(NN-s.Matrix.vstack(s.Matrix([[ff,0,0]]),s.Matrix.hstack(MM*qs,MM)))
    U0=-MM.adjugate()*MM.diff(b)+s.diff(ff,b)*s.eye(2)
    V0=MM.adjugate()*MM.diff(a)-s.diff(ff,a)*s.eye(2)
    zz=s.Matrix([c,d])
    uu=U0*(zz+qs)-ff*qs.diff(b);vv=V0*(zz+qs)+ff*qs.diff(a)
    eq0(vf(tf(DD.diff(b)*NN))-uu)
    eq0(vf(tf(-DD.diff(a)*NN))-vv)
    jacobi(bivector(ff,uu,vv,0))
    # No nonzero highest homogeneous part of a target cubic is preserved.
    for degree in range(4):
        coeff=s.symbols('w0:'+str(degree+1))
        W=sum(coeff[i]*c**i*d**(degree-i)for i in range(degree+1))
        linear=U0*zz
        eq=s.Poly(s.expand(linear[0]*s.diff(W,c)+linear[1]*s.diff(W,d)-s.trace(U0)*W),a,b,c,d).coeffs()
        assert s.linsolve(eq,coeff)==s.FiniteSet(tuple(0 for _ in coeff))
    # Homogeneous target degree two determines the horizontal quadratic.
    q0,q1,q2=s.symbols('v0 v1 v2');w=MM*zz
    eq=s.Poly(s.expand(q0*w[0]**2+q1*w[0]*w[1]+q2*w[1]**2+
                       (U0*zz)[0]*(V0*zz)[1]-(U0*zz)[1]*(V0*zz)[0]),a,b,c,d).coeffs()
    expected=(0,1,0) if name=='secant' else (0,0,1)
    assert s.linsolve(eq,(q0,q1,q2))==s.FiniteSet(expected)
    print(name+': corrected r=-1 linear determinant family, Jacobi, no additional pure cubic, horizontal quadratic PASS.')

# Local Smith(0,0,1): the pole wedge vanishes for all tangential residues.
y0,y1,y2,h0,h1=s.symbols('y0 y1 y2 h0 h1')
y=s.Matrix([y0,y1,y2]);PP=s.diag(0,0,1)
QQ=s.Matrix([[0,0,0],[0,0,0],[h0,h1,0]])
eq0(s.Matrix.hstack(y,PP*y,QQ*y).det())
print('Smith001 scalar-residue obstruction: universal beta(P,Q0)=0 PASS.')
print('PASS: trivial reduced-three-line residual exhaustion algebra verified.')
