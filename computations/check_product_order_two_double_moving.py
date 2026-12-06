"""All tangent-source double-line structures with constant repeated row m.

2026-12-07 / v0.28. Python 3 + SymPy.  Proves exact finite coefficient
identities; geometric C-log reduction and monodromy arguments are in the text.
"""
import itertools
import sympy as s
import check_product_order_two_pencil_tangent as base

a,b,c,d=base.coords
coords=(a,b,c,d);f=b-a*a

def zero(expr):
    assert all(s.cancel(q)==0 for q in expr)

def biv(u,v,B,ff=f):
    P=s.zeros(4)
    for (i,j),q in zip(itertools.combinations(range(4),2),(ff,*u,*v,B)):
        P[i,j],P[j,i]=q,-q
    return P

def pf(P):
    return s.expand(P[0,1]*P[2,3]-P[0,2]*P[1,3]+P[0,3]*P[1,2])

def push(P,forward,inverse,scale=1):
    J=s.Matrix(forward).jacobian(coords)
    return (scale*J*P*J.T).subs(inverse,simultaneous=True)

def pair(x):
    return (x[2]+a*x[0]+b*x[4]+a*a*x[6]+a*b*x[7],
            x[3]+b*x[1]+a*x[5]+a*b*x[6]+b*b*x[7])

def lift(uv):
    L=s.Matrix(uv).jacobian((c,d));tr=s.trace(L);out=s.zeros(3)
    out[0,0]=-tr/3;out[1:,1:]=L-s.eye(2)*tr/3
    out[1:,0]=s.Matrix(uv)-L*s.Matrix([c,d])
    return out

def globality(u,v):
    xx=s.symbols('global0:8');up,vp=pair(xx)
    for i in range(2):
        assert s.linsolve(base.coeffs([u[i]-up,v[i]-vp]),xx)!=s.EmptySet

# Flat C-log 2x2 connection in the full conic tangent-field basis.
A=s.Matrix(2,2,s.symbols('A0:4'));B=s.Matrix(2,2,s.symbols('B0:4'));D=s.Matrix(2,2,s.symbols('D0:4'))
U=A+a*B+(2*a*a-b)*D;V=2*a*A+2*b*B+2*a*b*D
flat=f*(U.diff(a)+V.diff(b))-f.diff(a)*U-f.diff(b)*V+V*U-U*V
comm=lambda X,Y:X*Y-Y*X
zero(flat-f*(B+2*a*D-2*comm(A,B)-4*a*comm(A,D)-2*b*comm(B,D)))
r,b0,d0=s.symbols('r b0 d0');zz=s.Matrix([c,d])
for rr,N,wanted in [(s.Rational(1,2),s.Matrix([[0,1],[0,0]]),2*d*d),
                     (s.Rational(3,2),s.Matrix([[0,0],[1,0]]),-3*c*c)]:
    AA=s.diag(-rr,-1);UU=AA+a*b0*N+(2*a*a-b)*d0*N;VV=2*a*AA+2*b*b0*N+2*a*b*d0*N
    assert s.expand(s.det(s.Matrix.hstack(UU*zz,VV*zz))-f*(b0+2*a*d0)*wanted)==0
# All-r translation constraints; exact ideal equality over QQ, no specialization.
x=s.symbols('x0:8');ux,vx=pair(x)
flat_scalar=f*(s.diff(ux,a)+s.diff(vx,b))-(1-r)*(f.diff(a)*ux+f.diff(b)*vx)
target=[x[7],(2*r+1)*x[6],2*(1-r)*x[4]+(r+2)*x[6],x[0]+r*x[1],
        (2*r+1)*(r-1)*x[1],(1-r)*(2*x[2]-x[5]),(r-1)*x[3]]
assert base.gb(base.coeffs([flat_scalar]),list(x)+[r])==base.gb(target,list(x)+[r])
print('C-log block equations, leading rank-two obstruction and all-half-integer translation strata: PASS')

k,q=s.symbols('k q')
normals={
 'minus':(s.Matrix([(c+k*a)/2,-d]),s.Matrix([a*c+k*b,-2*a*d+q]),k*d),
 'plus':(s.Matrix([-c/2+a*d+q,-d]),s.Matrix([-a*c+2*b*d,-2*a*d+q]),2*d*d),
 'three':(s.Matrix([-3*c/2,-d+a*c]),s.Matrix([-3*a*c,-2*a*d+2*b*c+q]),-3*c*c)}
projectors={
 'minus':s.Matrix([0,1,0])*s.Matrix([[k*a,1,0]]),
 'plus':s.Matrix([0,1,0])*s.Matrix([[-2*q,1,2*a]]),
 'three':s.Matrix([0,1,-2*a])*s.Matrix([[0,1,0]])}
expected_pf={'minus':-q*(c+k*a)/2,'plus':q*(c/2+a*d-q),'three':3*q*c/2}
for name,(u,v,Bpure)in normals.items():
    P=biv(u,v,Bpure);zero(base.jacobi(P));assert s.expand(pf(P)-expected_pf[name])==0
    PP=projectors[name];UU,VV=lift(u),lift(v)
    zero(PP*PP-PP);assert s.trace(PP)==1
    zero(f*PP.diff(a)+VV*PP-PP*VV);zero(f*PP.diff(b)-UU*PP+PP*UU)
print('Three universal normal forms: full Jacobi, Pfaffians and degree-one spectral projectors PASS')

# All 16 translation coefficients, then full cubic Jacobi (B is at most quadratic).
y=s.symbols('y0:8');h0,h1,h2=s.symbols('h0 h1 h2');uy,vy=pair(y)
blocks={
 'minus':(s.Matrix([c/2,-d]),s.Matrix([a*c,-2*a*d]),0),
 'plus':(s.Matrix([-c/2+a*d,-d]),s.Matrix([-a*c+2*b*d,-2*a*d]),2*d*d),
 'three':(s.Matrix([-3*c/2,-d+a*c]),s.Matrix([-3*a*c,-2*a*d+2*b*c]),-3*c*c)}
for name,(u,v,B2)in blocks.items():
    P=biv(u+s.Matrix([ux,uy]),v+s.Matrix([vx,vy]),B2+h0+h1*c+h2*d)
    J=base.jacobi(P);sol=next(iter(s.linsolve(base.coeffs(J[:2],coords),x+y)))
    sub=dict(zip(x+y,sol));free=sorted(set().union(*(v.free_symbols for v in sol)),key=str)
    equations=base.coeffs([j.subs(sub,simultaneous=True)for j in J[2:]],coords)
    if name=='minus':
        relations=[x[1]-h2,x[6],y[1],y[2]-y[5]/2,y[4],2*h0+h2*y[5],h1]
        finish={x[1]:h2,x[6]:0,y[1]:0,y[2]:y[5]/2,y[4]:0,h0:-h2*y[5]/2,h1:0}
        inv={c:c-x[5],d:d+y[5]/2};par={k:h2,q:y[3]}
    elif name=='plus':
        relations=[y[1],h2/4+y[2],h2/2+y[5],h0-h2*h2/8,h1]
        finish={y[1]:0,y[2]:-h2/4,y[5]:-h2/2,h0:h2*h2/8,h1:0}
        inv={c:c+x[5],d:d-h2/4};par={q:y[3]}
    else:
        relations=[h1/6+y[0],h1/3+y[1],y[2]-y[5]/2,y[4],h0+h1*h1/12,h2]
        finish={y[0]:-h1/6,y[1]:-h1/3,y[2]:y[5]/2,y[4]:0,h0:-h1*h1/12,h2:0}
        inv={c:c+h1/6,d:d+y[5]/2};par={q:y[3]}
    assert base.gb(equations,free+[h0,h1,h2])==base.gb(relations,free+[h0,h1,h2])
    solved=P.subs(sub,simultaneous=True).subs(finish,simultaneous=True).subs(inv,simultaneous=True)
    normal=biv(*normals[name]).subs(par,simultaneous=True)
    zero(solved-normal)
    print(name+': complete 16-variable extension, residual ideal and constant translation PASS')

# First family: a polynomial deformation and exact U_x membership.
t=s.symbols('t');ft=b+t*t*b*b-a*a;H=1+2*t*t*b
u=s.Matrix([H*c/2+k*a/2-k*t*b/2+k*t*a*a+k*t*t*a*b,
            -H*d-2*q*t*t*a-4*q*t**3*b-2*q*t])
v=s.Matrix([a*c+k*b+k*t*a*b+k*t*t*b*b,-2*a*d+2*q*t*t*b+q])
Pminus=biv(u,v,(k-2*t*c)*(d+q*t),ft);zero(base.jacobi(Pminus));globality(u,v)
zero(Pminus.subs(t,0)-biv(*normals['minus']))
forward=[1+2*t*(a+t*b),1+2*t*(-a+t*b),c-k/(2*t),d+q*t]
inv={a:(a-b)/(4*t),b:(a+b-2)/(4*t*t),c:c+k/(2*t),d:d-q*t}
K,Q=s.symbols('K Q',nonzero=True)
rho=biv(s.Matrix([a*c/2+K*a*a,-a*d]),s.Matrix([-b*c/2+K*(a*b-2),b*d+Q*a]),-c*d,a*b-1)
zero(push(Pminus,forward,inv,1/(2*t))-rho.subs({K:k/(4*t),Q:2*q*t},simultaneous=True))
import check_product_weighted_solvable_components as weighted
ups=s.zeros(4)
for (i,j),poly in weighted.point().items():
    ups[i,j]=sum(co*s.prod(v**ex for v,ex in zip(coords,mon))for mon,co in poly.items());ups[j,i]=-ups[i,j]
zero(push(ups,[b,a,-2*K/c,-Q*d/c],{a:b,b:a,c:-2*K/c,d:2*K*d/(Q*c)},-s.Rational(1,2))-rho)
print('Minus family: universal global Poisson deformation and exact U_x identification PASS')

# Third family: projective target change and a polynomial Y_x deformation.
Pthree=biv(*normals['three'])
changed=push(Pthree,[a,b,1/c,d/c],{a:a,b:b,c:1/c,d:d/c})
ss=s.symbols('ss');w=a+t*b
A=s.Matrix([[3*H/2,0],[-q*t,H/2]]);D=s.Matrix([[3*a,0],[q,a]]);centre=s.Matrix([0,ss*w])
u=A*zz+ft*centre.diff(b)-A*centre;v=D*zz-ft*centre.diff(a)-D*centre
PY=biv(u,v,-3*c*(2*t*d+ss)/2,ft);zero(base.jacobi(PY));globality(u,v)
zero(PY.subs({t:0,ss:-2},simultaneous=True)-changed)
forward=[1+2*t*(a+t*b),1+2*t*(-a+t*b),c,d/(2*q*t)+ss/(4*q*t*t)]
inv={a:(a-b)/(4*t),b:(a+b-2)/(4*t*t),c:c,d:2*q*t*d-ss/(2*t)}
KK=ss/(4*q*t*t)
Ynormal=biv(s.Matrix([3*a*c/2,a*d/2-KK*a*a/2]),
            s.Matrix([-3*b*c/2,-b*d/2+c-KK*a*b/2+KK]),-3*c*d/2,a*b-1)
zero(push(PY,forward,inv,1/(2*t))-Ynormal)
print('Three family: target change, universal global Poisson deformation and exact Y_x identification PASS')

# Second family: secant-source deformation with only signed/order-two monodromy.
A=s.Matrix([[-H/2,a*H+t*(2*a*a-b)],[0,-H]])
D=s.Matrix([[-a,2*b*(1+t*t*b)+2*t*a*b],[0,-2*a]])
u=A*zz+q*s.Matrix([1-4*t*a+4*t*t*b-4*t**3*a*b,2*t-2*t*t*a+4*t**3*b])
v=D*zz+q*s.Matrix([-2*t*b-4*t**3*b*b,1+2*t*t*b])
Pplus=biv(u,v,2*(d-t*c)*(d-t*q),ft);zero(base.jacobi(Pplus));globality(u,v)
zero(Pplus.subs(t,0)-biv(*normals['plus']))
UU,VV=lift(u),lift(v)
for idx,weight in enumerate([-s.Rational(1,2),0,s.Rational(1,2)]):
    assert s.expand(VV[idx,idx]-weight*ft.diff(a))==0
    assert s.expand(-UU[idx,idx]-weight*ft.diff(b))==0
assert UU[0,1]==UU[0,2]==UU[2,1]==VV[0,1]==VV[0,2]==VV[2,1]==0
print('Plus family: universal global Poisson deformation, correct limit and triangular scalar exponents PASS')
print('PASS: all constant repeated rows exhausted; the four linear-row inputs remain open.')
