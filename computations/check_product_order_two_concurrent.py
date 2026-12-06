"""Exact local identities for order-two concurrent/double-line residues.

The global proof uses rational Fuchs frames, the regular spectral splitting,
and the vanishing of residues of exact rational differentials. The script
checks the complete symbolic pole identities; it does not replace those
geometric arguments or classify all tangent-source connections.
2026-12-07 / v0.26. Requires SymPy.
"""
import sympy as s

u0,u1,v0,v1,du0,du1,dv0,dv1=s.symbols('u0 u1 v0 v1 du0 du1 dv0 dv1')
y0,y1,y2,t,tau,h,c,r,A=s.symbols('y0 y1 y2 t tau h c r A')
G=s.Matrix([[u0,v0],[u1,v1]])
dG=s.Matrix([[du0,dv0],[du1,dv1]])
D=G.det();K=G.inv()*dG;k=K[1,0]
assert s.cancel(k-(u0*du1-u1*du0)/D)==0
P=s.diag(0,1,r);Q=s.zeros(3);Q[1,0]=k
y=s.Matrix([y0,y1,y2])
beta=s.Matrix.hstack(y,P*y,Q*y).det()
assert s.cancel(beta+r*k*y0*y0*y2)==0

# tau represents t**r; keeping it separate avoids any branch assumptions.
N=s.Matrix([[u0,t*v0,0],[u1,t*v1,0],[0,0,h*tau]])
z=N*y
C0=z[2]*(z[0]**2+c*z[2]**2)
S=s.cancel(C0/N.det())
expected=y2/D*((u0*y0+t*v0*y1)**2/t+c*h*h*tau*tau*y2*y2/t)
assert s.cancel(S-expected)==0
assert s.Poly(s.expand(t*D*expected),y0,y1,y2).coeff_monomial(y0*y0*y2)==u0*u0

# Pole matching u0**2/D=-A*r*k implies dw=-ds/(A*r).
# Verify this as a polynomial syzygy, without dividing by a possibly
# vanishing symbolic expression in the checking step.
dw=(u0*du1-u1*du0)/(u0*u0)
pole=u0*u0+A*r*(u0*du1-u1*du0)
assert s.cancel(A*r*u0*u0*(dw+1/(A*r))-pole)==0
print('General block gauge, cubic residual, beta=-r*k*y0^2*y2, and exact-residue identity: PASS')

# The coefficient c can vanish: the pole identity above is unchanged.
assert s.cancel(S.subs(c,0)-y2*(u0*y0+t*v0*y1)**2/(t*D))==0
print('The same complete pole identity covers double-plus-single residuals (c=0): PASS')

# Highest non-log coefficient for an arbitrary two-dimensional Smith gap.
p=s.symbols('p',integer=True,nonnegative=True)
R=s.diag(0,p,r)
assert s.cancel(s.Matrix.hstack(y,R*y,Q*y).det()+r*k*y0*y0*y2)==0
# Non-log order of G^-1 G_s at entry (1,0) is t**(-p): only p=1
# can have a nonzero coefficient and exactly a simple pole.
print('Gap and residue remain symbolic; Fuchs simple-pole reduction is the lemma in the manuscript.')

# A nonconstant-projector tangent-source concurrent example belongs to C.
# Verify all six coefficients of its explicit projective orbit identity.
import check_product_conic_component as conic
a,b,c,d=s.symbols('a b c d')
coords=(a,b,c,d)
U=s.Matrix([[-a/2,(-a*a+a)/2,0],
            [s.Rational(1,2),(a-1)/2,0],
            [2*a+b/2+2,a*a+a*b/2-2,s.Rational(1,2)]])
V=s.Matrix([[a,-a*b/2-a+b,a/2],
            [-1,-a+b/2+1,-s.Rational(1,2)],
            [b-2,a*b-2*a+b*b/2+2,-b/2-1]])
projector=s.Matrix([1-a,1,b])*s.Matrix([[1,a,0]])
vec=s.Matrix([1-a,1,b]);row=s.Matrix([[1,a,0]]);f=b-a*a
assert all(s.expand(z)==0 for z in V*vec+f*vec.diff(a))
assert all(s.expand(z)==0 for z in U*vec-f*vec.diff(b))
assert all(s.expand(z)==0 for z in row*V-f*row.diff(a))
assert all(s.expand(z)==0 for z in row*U+f*row.diff(b))
assert s.expand((2*a*U-V)[0,0])==-a*a-a
assert all(s.expand(q)==0 for q in projector*projector-projector)
assert all(s.expand(q)==0 for q in (b-a*a)*projector.diff(a)+V*projector-projector*V)
assert all(s.expand(q)==0 for q in (b-a*a)*projector.diff(b)-U*projector+projector*U)
yy=s.Matrix([1,c,d]);uu=U*yy;vv=V*yy
pairs=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
coefficients=(b-a*a,uu[1]-c*uu[0],uu[2]-d*uu[0],
              vv[1]-c*vv[0],vv[2]-d*vv[0],-2*c**3+c*c*d+2*c*c-c)
candidate=s.zeros(4)
for (i,j),q in zip(pairs,coefficients):
    candidate[i,j]=s.expand(q);candidate[j,i]=-candidate[i,j]
point=s.zeros(4)
for (i,j),q in conic.family(0,1).items():
    point[i,j]=sum(v*s.prod(z**e for z,e in zip(coords,ex))for ex,v in q.items())
    point[j,i]=-point[i,j]
new=(a+b,2*b,-1/c,-2*(d+c+1)/c)
inverse=(a-b/2,b/2,-1/c,(d+2)/(2*c)-1)
J=s.Matrix(new).jacobian(coords)
transformed=(J*point*J.T)/2
transformed=transformed.applyfunc(lambda q:s.cancel(q.subs(dict(zip(coords,inverse)),simultaneous=True)))
assert all(s.cancel(transformed[i,j]-candidate[i,j])==0 for i,j in pairs)
pf=candidate[0,1]*candidate[2,3]-candidate[0,2]*candidate[1,3]+candidate[0,3]*candidate[1,2]
ell=1+a*c
rr=d+2*(a+1)+(2*a*a-b-2)*c
assert s.expand(pf+ell*((b-a*a)*ell*ell+rr*rr/4))==0
print('Tangent concurrent example: pi=(X,Y)_*Pi_C(0,1)/2, all six coefficients and Pfaffian: PASS')
print('PASS: local exact-residue identities and the explicit C-membership identity.')
