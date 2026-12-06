"""Tangent concurrent exhaustion and bounded double-line row inputs.

2026-12-07 / v0.27. Python 3 + SymPy.  Reuses the exact global 64-variable
basis from check_product_order_two_pencil_tangent.py (no import-time checks).
Geometric square extraction and scalar residues are proved in the manuscript.
"""
import itertools
import sympy as s
import check_product_order_two_pencil_tangent as base

a,b,c,d=base.coords
f=base.f
half=s.Rational(1,2)
xs,U,V=base.xs,base.U,base.V
coords=(a,b,c,d)

def zero(expressions):
    assert all(s.cancel(q)==0 for q in expressions)

def bivector(u,v,B,source=f):
    P=s.zeros(4)
    for (i,j),q in zip(itertools.combinations(range(4),2),(source,*u,*v,B)):
        P[i,j],P[j,i]=q,-q
    return P

def gb(equations,variables):
    return s.groebner(equations,*variables,domain=s.QQ,order='lex')

# The adjugate identity is valid for arbitrary rows; no inverse of Q occurs.
u0,u1,u2,v0,v1,v2,g=s.symbols('u0 u1 u2 v0 v1 v2 g')
u=s.Matrix([u0,u1,u2]);v=s.Matrix([v0,v1,v2]);Q=u*u.T+g*v*v.T
zero(Q.adjugate()-g*u.cross(v)*u.cross(v).T)
assert [(dd,ee)for dd in range(4)for ee in range(4)if dd+2*ee<=3]==[
    (0,0),(0,1),(1,0),(1,1),(2,0),(3,0)]
assert {kk for kk in range(1,8,2)for ee in range(4)if kk<=ee}=={1,3}
# Highest-degree identities used to eliminate k=3 and d=2.
E,T,W,N=s.symbols('E T W N')
m3=a**3*E-3*a*b*E/2
assert s.Poly(s.expand(m3*m3+f**3*E*E),a,b).coeff_monomial(a*a*b*b)==-3*E*E/4
ell2=a*a*T+a*W-b*T/4+E
nn=-a*b*T/2-b*W/2+N
qq=s.expand(b*ell2*ell2+2*a*ell2*nn+nn*nn)
assert s.Poly(qq.subs(a,0),b).coeff_monomial(b**3)==T*T/16
print('Rank-one adjugate, finite degree lists and highest-degree obstructions: PASS')

# The unique degree-one row pair: all 64 coefficients, not a selected ansatz.
ell=s.Matrix([[1,a,0]]);m=s.Matrix([[a,a*a-b/2,1]])
equations=base.coeffs(list(ell*V-f*ell.diff(a))+list(ell*U+f*ell.diff(b))+
    list(m*V-f*m.diff(a)+m*f.diff(a)/2)+list(m*U+f*m.diff(b)-m*f.diff(b)/2))
sol=next(iter(s.linsolve(equations,xs)))
sub=dict(zip(xs,sol));free=sorted(set().union(*(q.free_symbols for q in sol)),key=str)
assert free==[xs[61]]
u=U.subs(sub,simultaneous=True).applyfunc(s.expand)
v=V.subs(sub,simultaneous=True).applyfunc(s.expand)
zero(f*(u.diff(a)+v.diff(b))-f.diff(a)*u-f.diff(b)*v+v*u-u*v)
expected_B=c*c*d-c/2
expected=[base.bs[j]-s.Poly(expected_B,c,d).coeff_monomial(base.monomials[j])for j in range(10)]
assert gb(base.coeffs(base.jacobi(base.bivector(u,v)),coords),list(base.bs)+free)==gb(expected,list(base.bs)+free)
tau=s.symbols('tau');u=u.subs(xs[61],tau);v=v.subs(xs[61],tau)
P=base.bivector(u,v,expected_B)
y0,y1,y2=s.symbols('y0 y1 y2');yy=s.Matrix([y0,y1,y2]);ly=(ell*yy)[0];my=(m*yy)[0]
Bh=y1*y1*y2-y0*y0*y1/2
assert s.expand(f*Bh-s.det(s.Matrix.hstack(yy,u*yy,v*yy))+2*tau*ly*(my*my+f*ly*ly))==0
projector=s.Matrix([1-4*tau*a,4*tau,-a+2*tau*b])*ell
zero(projector*projector-projector)
zero(f*projector.diff(a)+v*projector-projector*v)
zero(f*projector.diff(b)-u*projector+projector*u)
lam=s.symbols('lam',nonzero=True)
forward=s.Matrix([lam*a,lam*lam*b,c/lam,lam*d]);inv={a:a/lam,b:b/lam**2,c:lam*c,d:d/lam}
J=forward.jacobian(coords)
pushed=(J*P*J.T/lam).subs(inv,simultaneous=True)
zero(pushed-P.subs(tau,tau/lam))
print('Complete 64-coefficient row-pair solution, Jacobi ideal, Pfaffian, projector and orbit scaling: PASS')

# Exact identification of tau=1/4 with the known C component.
import check_product_conic_component as conic
Cpoint=s.zeros(4)
for (i,j),poly in conic.family(0,1).items():
    Cpoint[i,j]=sum(co*s.prod(z**ex for z,ex in zip(coords,mon))for mon,co in poly.items())
    Cpoint[j,i]=-Cpoint[i,j]
forward=s.Matrix([a+b,2*b,-1/c,-d/c]);inv={a:a-b/2,b:b/2,c:-1/c,d:d/c}
J=forward.jacobian(coords)
pushed=(J*Cpoint*J.T/2).subs(inv,simultaneous=True)
zero(pushed-P.subs(tau,s.Rational(1,4)))
print('The degree-one row family belongs to C: all six coefficient identities PASS')

# All 16 global translation coefficients for each trace-zero linear block.
x=s.symbols('x0:8');z=s.symbols('z0:8');h0,h1,h2=s.symbols('h0 h1 h2')
def pair(xx):
    return (xx[2]+a*xx[0]+b*xx[4]+a*a*xx[6]+a*b*xx[7],
            xx[3]+b*xx[1]+a*xx[5]+a*b*xx[6]+b*b*xx[7])
ux,vx=pair(x);uz,vz=pair(z)
blocks={'D':(s.Matrix([-c/2,a*c+d/2]),s.Matrix([d,b*c]),-c*c/2),
        'W':(s.Matrix([c/2,-d/2]),s.Matrix([a*c,-a*d-2*c]),s.Integer(0))}
for kind,(uu,vv,B2)in blocks.items():
    PP=bivector(uu+s.Matrix([ux,uz]),vv+s.Matrix([vx,vz]),B2+h0+h1*c+h2*d)
    jac=base.jacobi(PP)
    sol=next(iter(s.linsolve(base.coeffs(jac[:2],coords),x+z)))
    sub=dict(zip(x+z,sol));free=sorted(set().union(*(q.free_symbols for q in sol)),key=str)
    equations=base.coeffs([q.subs(sub,simultaneous=True)for q in jac[2:]],coords)
    target=[h1+z[1],h2]if kind=='D'else[z[1],-2*h2+z[2]-z[5]/2,h1]
    assert free==([z[1],z[2]]if kind=='D'else[z[1],z[2],z[3],z[5]])
    assert gb(equations,free+[h0,h1,h2])==gb(target,free+[h0,h1,h2])
    solved=PP.subs(sub,simultaneous=True)
    if kind=='D':
        solved=solved.subs({h1:-z[1],h2:0},simultaneous=True)
        shifted=solved.subs({c:c-z[1],d:d-2*z[2]},simultaneous=True)
        normal=bivector(s.Matrix([-c/2,a*c+d/2]),s.Matrix([d,b*c]),
                         -c*c/2+h0+z[1]**2/2)
    else:
        kk=z[2]-z[5]/2
        solved=solved.subs({z[1]:0,h1:0,h2:kk/2},simultaneous=True)
        shifted=solved.subs({c:c+z[3]/2,d:d+2*z[2]},simultaneous=True)
        normal=bivector(s.Matrix([(c+a*kk)/2,-d/2]),
                         s.Matrix([a*c+b*kk,-a*d-2*c-2*a*kk]),
                         h0+kk*z[2]+kk*d/2)
    # These are constant target translations, whose Jacobian is the identity.
    zero(shifted-normal)
    print(kind+': all 16 affine coefficients, ideal equality and exact constant-translation normalization PASS')

# Universal W family and its explicit deformation into the known B_y family.
k,h,t=s.symbols('k h t')
ft=b+t*t*b*b-a*a;H=1+2*t*t*b;w=a+t*b
A=s.Matrix([[H/2,0],[2*t,-H/2]]);BB=s.Matrix([[a,0],[-2,-a]])
centre=s.Matrix([-k*w,0]);zz=s.Matrix([c,d])
u=A*zz+ft*centre.diff(b)-A*centre
v=BB*zz-ft*centre.diff(a)-BB*centre
Bpure=-t*c*d+k*d/2+h
Pt=bivector(u,v,Bpure,ft)
zero(base.jacobi(Pt))
assert s.expand(ft*Bpure-s.det(s.Matrix.hstack(u,v))-
    ((1+2*t*w)*(c+k*w)**2-t*ft*(c+k*w)*d+h*ft))==0
# Its mixed fields satisfy the exact global eight-coefficient Euler condition.
for i in range(2):
    generic=pair(x)
    answer=s.linsolve(base.coeffs([u[i]-generic[0],v[i]-generic[1]]),x)
    assert answer!=s.EmptySet
forward=s.Matrix([1+2*t*(a+t*b),1+2*t*(-a+t*b),c-k/(2*t),-d/(4*t)])
inv={a:(a-b)/(4*t),b:(a+b-2)/(4*t*t),c:c+k/(2*t),d:-4*t*d}
J=forward.jacobian(coords)
pushed=(J*Pt*J.T/(2*t)).subs(inv,simultaneous=True)
K=k/(2*t);HH=-h/(8*t*t)
expected=bivector(s.Matrix([a*c/2+K*a*a/2,-a*d/2]),
                  s.Matrix([-b*c/2+K*(a*b/2-1),b*d/2+c+K*a]),-c*d/2+HH,a*b-1)
zero(pushed-expected)
print('Universal W deformation: globality, full Jacobi, Pfaffian and exact B_y identification PASS')
print('PASS: tangent concurrent exhaustion certificates and bounded double-line degree inputs.')
