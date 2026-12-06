"""Independent exact checks of all tangent-conic C-log branches and their lifts.

2026-12-06 / v0.21. Requires SymPy.
Includes universal source identities, every cubic-kernel branch, semisimple lifts,
the upper-Jordan lift, and the exact projective conversion to secant coordinates.
"""
import itertools
import sympy as s

a,b,c,d,r,v,q,p=s.symbols("a b c d r v q p")
tau,ss=s.symbols("tau ss")
vars=[a,b,c,d]

# Universal cubic Jacobi reduction, independent of the target matrix entries.
u=s.Matrix([-1-tau*(2*a*a-b),-a,2*a*a-b])
ww=s.Matrix([-2*a*(1+tau*b),-2*b,2*a*b])
def wedge_coeff(z,w):
    return s.Matrix([z[0]*w[1]-z[1]*w[0],z[0]*w[2]-z[2]*w[0],z[1]*w[2]-z[2]*w[1]])
f_univ=(1+tau*b)*(b-a*a)
linear=-f_univ*(u.diff(a)+ww.diff(b))+s.diff(f_univ,a)*u+s.diff(f_univ,b)*ww
assert all(s.expand(z)==0 for z in linear-(b-a*a)*s.Matrix([0,1-tau*b,-2*a]))
assert all(s.expand(z)==0 for z in wedge_coeff(u,ww)-(b-a*a)*s.Matrix([2*(1-tau*b),-4*a,-2*b]))
em,en,ep,bmn,bmp,bnp=s.symbols("em en ep bmn bmp bnp")
acts=s.Matrix([em+bmn,en-2*bmp,ep+2*tau*bmn+bnp])
betas=s.Matrix([bmn,bmp,bnp]);errors=s.Matrix([em,en,ep])
assert s.expand((u.dot(acts)+(wedge_coeff(u,u.diff(a))+wedge_coeff(ww,u.diff(b))).dot(betas))-u.dot(errors))==0
assert s.expand((ww.dot(acts)+(wedge_coeff(u,ww.diff(a))+wedge_coeff(ww,ww.diff(b))).dot(betas))-ww.dot(errors))==0
print("Universal f_t flatness and three cubic equations: checked.")

x,y,z=s.symbols("x y z");YY=s.Matrix([x,y,z])
mons=[x**i*y**j*z**(3-i-j) for i in range(4) for j in range(4-i)]
def deriv(M,F):
    return s.expand(sum(val*s.diff(F,var) for val,var in zip(M*YY,YY)))
def beta(M,N):
    return s.expand(s.Matrix.hstack(YY,M*YY,N*YY).det())
def eij(i,j):
    A=s.zeros(3);A[i,j]=1;return A
def coeffs(F):
    return s.Matrix([s.Poly(s.expand(F),x,y,z).coeff_monomial(m) for m in mons])
def check_relations(M,N,P,B,t):
    assert M*N-N*M==-N/2
    assert M*P-P*M==-P/2
    assert N*P-P*N==s.zeros(3)
    eq=[deriv(M,B)-beta(M,N),deriv(N,B)+2*beta(M,P),deriv(P,B)-2*t*beta(M,N)-beta(N,P)]
    assert all(s.cancel(e)==0 for e in eq),list(map(s.factor,eq))
def invariant_kernel(M,*Ns):
    A=s.Matrix.hstack(*[coeffs(deriv(M,m)) for m in mons])
    for N in Ns:A=A.col_join(s.Matrix.hstack(*[coeffs(deriv(N,m)) for m in mons]))
    return [s.expand(sum(vv*mm for vv,mm in zip(vec,mons)))for vec in A.nullspace()]

Mc=s.diag(-s.Rational(1,6),s.Rational(1,3),-s.Rational(1,6));Nc=eij(0,1);Pc=eij(2,1)
Bc=-x*x*y/2-y*y*z
check_relations(Mc,Nc,Pc,Bc,0)
assert invariant_kernel(Mc,Nc,Pc)==[]
Mi=s.diag(-s.Rational(1,3),s.Rational(1,6),s.Rational(1,6));Ni=eij(0,1);Pi=eij(0,2)
check_relations(Mi,Ni,Pi,0,0)
assert invariant_kernel(Mi,Ni,Pi)==[]
Mpr=s.diag(-s.Rational(1,2),0,s.Rational(1,2));Npr=eij(0,1)+eij(1,2)
check_relations(Mpr,Npr,s.zeros(3),2*beta(Mpr,Npr),0)
assert invariant_kernel(Mpr,Npr)==[]
Mlow=s.diag(-s.Rational(1,3),s.Rational(1,6),s.Rational(1,6))+v*eij(2,1)
assert invariant_kernel(Mlow,eij(0,1))==[]
check_relations(Mlow,eij(0,1),s.zeros(3),2*beta(Mlow,eij(0,1)),0)
print("Common-kernel, common-image, principal, lower-Jordan branches: checked.")

# All four weights of ker(D_E01)_3, not only selected resonances.
weights=[s.factor(deriv(s.diag(r-s.Rational(1,2),r,s.Rational(1,2)-2*r),y**j*z**(3-j))/(y**j*z**(3-j)))for j in range(4)]
assert all(s.expand(left-right)==0 for left,right in zip(weights,[s.Rational(3,2)-6*r,1-3*r,s.Rational(1,2),3*r]))
for rr,K in [(s.Integer(0),q*y**3),(s.Rational(1,4),q*z**3),(s.Rational(1,3),q*y*z**2)]:
    Mr=s.diag(rr-s.Rational(1,2),rr,s.Rational(1,2)-2*rr);Nr=eij(0,1)
    ar=3*rr-s.Rational(1,2)
    Blift=2*beta(Mr,Nr)+K+2*ss*ar*x*y*z
    check_relations(Mr,Nr,ss*Nr,Blift,-ss**2)
    assert len(invariant_kernel(Mr,Nr))==1
    print("Semisimple resonance lift",rr,"checked.")

# Common-kernel normal form equals q_0 / 2 after y_1,y_2 exchange.
perm=s.Matrix([[1,0,0],[0,0,1],[0,1,0]])
mq=s.diag(-s.Rational(1,3),-s.Rational(1,3),s.Rational(2,3))
nq=-eij(0,2);pq=eij(1,2)
assert perm*(mq/2)*perm==Mc
assert perm*nq*perm==-Nc
assert perm*pq*perm==Pc
assert s.expand(-((x*x*z/2+y*z*z).subs({y:z,z:y},simultaneous=True))-Bc)==0
print("Common-kernel representative equals q0/2 with target permutation.")

# Exact source change, including Poisson scalar and the signs of N_sec.
Apr=(1+2*ss*a+ss**2*b)/(1-ss**2*b)
Bpr=(1-2*ss*a+ss**2*b)/(1-ss**2*b)
Jpr=s.Matrix([Apr,Bpr]).jacobian([a,b])
EE=s.Matrix([1,2*a]);HH=s.Matrix([a,2*b]);FF=s.Matrix([2*a*a-b,2*a*b])
XX=EE-ss**2*FF;ZZ=HH-ss*FF-XX/(2*ss)
assert s.factor((1-ss**2*b)*(b-a*a)*Jpr.det()-2*ss*(Apr*Bpr-1))==0
assert all(s.factor(e)==0 for e in Jpr*XX-2*ss*s.Matrix([Apr,-Bpr]))
assert all(s.factor(e)==0 for e in Jpr*ZZ-s.Matrix([-(2-Apr*Bpr),Bpr**2]))
print("Projective source change and secant normalization: checked.")

# Independent direct four-variable Jacobi check of upper-Jordan lift.
t=-p**2
f=(1+t*b)*(b-a**2)
E=s.Matrix([1,2*a]); H=s.Matrix([a,2*b]); F=s.Matrix([2*a*a-b,2*a*b])
M=s.diag(r-s.Rational(1,2),r,s.Rational(1,2)-2*r)
M[0,2]=v
N=s.zeros(3);N[0,1]=1
Y=s.Matrix([1,c,d])
def vf(M):
    MY=M*Y
    return s.Matrix([MY[1]-c*MY[0],MY[2]-d*MY[0]])
R=-(E+t*F)*vf(M).T-H*vf(N).T+F*vf(p*N).T
alpha=3*r-s.Rational(1,2)
B=2*p*alpha*c*d-2*alpha*c*c*d+2*alpha*q*c*d*d
J=s.zeros(4);J[0,1]=f;J[2,3]=B
for i in range(2):
    for j in range(2): J[i,2+j]=s.expand(R[i,j])
for i in range(4):
    for j in range(i+1,4):J[j,i]=-J[i,j]

relation=p*v-(3*r-1)*q
for ijk in itertools.combinations(range(4),3):
    i,j,k=ijk
    jac=s.expand(sum(J[i,l]*s.diff(J[j,k],vars[l])+J[j,l]*s.diff(J[k,i],vars[l])+J[k,l]*s.diff(J[i,j],vars[l]) for l in range(4)))
    remainder=s.rem(jac,relation,p)
    assert s.expand(remainder)==0,(ijk,s.factor(jac))
    print("Jacobi",ijk,"=",s.factor(jac))
    assert s.cancel(jac.subs(p,(3*r-1)*q/v))==0

special={r:s.Rational(1,3),p:0}
for i,j in itertools.combinations(range(4),2):
    print("special J",(i,j),s.factor(J[i,j].subs(special)))
pf=s.factor(J[0,1]*J[2,3]-J[0,2]*J[1,3]+J[0,3]*J[1,2])
print("Pfaffian",pf)
print("All four Jacobi equations vanish under p*v=(3*r-1)*q.")

# Direct matrix diagonalization and cancellation of the extra cubic term.
diag_M=s.diag(r-s.Rational(1,2),r,s.Rational(1,2)-2*r)
g=s.eye(3)+v/(3*r-1)*eij(0,2)
assert (g*M*g.inv()-diag_M).applyfunc(s.cancel)==s.zeros(3)
Bg=2*p*alpha*(x-v*z/(3*r-1))*y*z-2*alpha*y*y*z+2*alpha*q*y*z*z
assert s.cancel((Bg-(2*p*alpha*x*y*z-2*alpha*y*y*z)).subs(p,(3*r-1)*q/v))==0
print("Upper-Jordan diagonalization and extra-term cancellation: checked.")
