"""One zero endpoint and a nonzero proportional neighbouring endpoint.

2026-12-10 / v0.57. Full second-pure degree identities, unrestricted S,
necessary flatness coefficients, and the three geometric membership routes.
The case L=0 is not covered. A negative transpose is not used.
"""
import sympy as s
import check_product_triangle_regular_nontriangular as reg
E,zero,comm,field=reg.E,reg.zero,reg.comm,reg.field
c,d=reg.c,reg.d
F=E(0,2);D=s.diag(s.Rational(2,3),-s.Rational(1,3),-s.Rational(1,3))
tau,alpha,lam,q,u,v,k,m,n=s.symbols('tau alpha lam q u v k m n')
# [C,F]=3F and wedge(C,F)=0 give C=3D+bE01+gF.
be,ge=s.symbols('be ge')
Csum=3*D+be*E(0,1)+ge*F
Z=(be*E(0,1)+ge*F)/3
zero(Z**2)
zero((s.eye(3)+Z)*Csum*(s.eye(3)-Z)-3*D)
zero((s.eye(3)+Z)*F*(s.eye(3)-Z)-F)
print('Actual target conjugation of A+H to 3D, preserving ordered endpoints: PASS')
A=s.diag((tau+4)/3,(-2*tau-2)/3,(tau-2)/3)+alpha*E(1,2)
H=3*D-A;Q=q*E(0,1)+u*F+v*E(1,2);K=k*E(0,1)+m*F+n*E(1,2);L=lam*F
ss=s.symbols('s0:8');S=reg.matrix(ss)
ms=[A,H,F,Q,s.zeros(3),S,K,L]
fs=reg.flat(ms)
zero(comm(A,F)-2*F);zero(comm(H,F)-F);zero(comm(A,H))
sub={ss[6]:0,ss[7]:-(tau+3)*q,ss[3]:(1-tau)*v,ss[4]:3*u-alpha*q-2*ss[0]}
# S00-S22 = 2s0+s4.
zero(fs[(1,0)].subs(sub))
zero([(fs[(2,1)]-lam*fs[(1,0)])[0,1]-(-2*tau*k+lam*(tau+3)*q),
      (fs[(2,1)]-lam*fs[(1,0)])[0,2]-(2*alpha*k+lam*(3*u-alpha*q)),
      (fs[(2,1)]-lam*fs[(1,0)])[1,2]-((2*tau+1)*n+lam*(1-tau)*v),
      fs[(2,0)][1,0].subs(sub)-(1-tau*tau)*v,
      fs[(2,0)][2,1].subs(sub)-(tau+1)*(tau+3)*q])
bv=s.symbols('b0:10');B=sum(x*y for x,y in zip(bv,reg.base.monomials))
Ts=reg.cubics(ms,B);EB=c*s.diff(B,c)+d*s.diff(B,d)
zero([Ts[2]-d*(3*B-EB-tau*c*d+alpha*d*d),
      Ts[0]+Ts[1]-3*(2*B-EB+(n-lam*v)*d**3)])
xs=s.symbols('x0:8');X=reg.matrix(xs)
operator=s.linear_eq_to_matrix(list(comm(A,X)+X),xs)[0]
# Use independent traceless coordinate entries, rather than rectangular determinant.
rows=[0,1,2,3,4,5,6,7]
zero([s.factor(operator[rows,:].det())+3*(1-tau*tau)*(1-(tau+2)**2)])
# Q's row covector and B's actual line are preserved in every q !=0 special branch.
ell=s.Matrix([[0,1,-alpha/tau]])
zero(ell*A-((-2*tau-2)/3)*ell)
zero(ell*H-((2*tau-1)/3)*ell)
for M in [F,lam*F,k*E(0,1)+m*F,q*E(0,1)-alpha*q/tau*F]:zero(ell*M)
x0,x1,x2=s.symbols('x0 x1 x2')
beta=s.symbols('beta')
conic=tau*x0*x1-alpha*x0*x2+beta*x2*x2
zero([s.hessian(conic,(x0,x1,x2)).det()+2*beta*tau*tau])
print('Endpoint L=nonzero scalar P: normal form identities, spectral exclusion, conic and Poisson-line memberships PASS')


def trace_pair_obstruction():
    """All coefficients: R=L=0 forbids tr(PK) != 0."""
    av,bv=s.symbols('aa0:8'),s.symbols('bb0:10')
    AA=reg.matrix(av)
    BB=sum(x*y for x,y in zip(bv,reg.base.monomials))
    J=E(2,0)
    equations=reg.cubic_coefficients([
        reg.lie(F,BB)-reg.wedge(AA,F),
        reg.lie(J,BB)+reg.wedge(AA,J)])
    coefficient,rhs=s.linear_eq_to_matrix(equations,av+bv)
    assert coefficient.rank()==12
    zero(rhs)
    solution=next(iter(s.linsolve(equations,av+bv)))
    substitution=dict(zip(av+bv,solution))
    u0,u1,u2,u3,u4,u5=bv[4:10]
    expected_A=s.Matrix([[u1/3,u4,2*u2],[0,-2*u1/3,0],[2*u0,u3,u1/3]])
    expected_B=c*(u0+u1*d+u2*d*d+u3*c+u4*c*d+u5*c*c)
    zero(AA.subs(substitution)-expected_A)
    zero([BB.subs(substitution)-expected_B])
    assert len(set().union(*(x.free_symbols for x in solution)))==6
    hv=s.symbols('hh0:8');HH=reg.matrix(hv)
    grading=list(comm(HH,F)-F)+list(comm(HH-expected_A,J)+J)
    coefficient,rhs=s.linear_eq_to_matrix(grading,hv)
    assert coefficient.rank()==7
    h=s.symbols('h')
    expected_H=s.Matrix([[h+1,u4,2*u2],[0,-2*h-1,0],[0,0,h]])
    zero(comm(expected_H,F)-F)
    zero(comm(expected_H-expected_A,J)+J)
    kappa=s.symbols('kappa',nonzero=True)
    obstruction=comm(expected_H,expected_A)+kappa*comm(J,F)
    zero([obstruction[2,0]+2*u0,obstruction[0,0]-4*u0*u2+kappa])
    print('Zero endpoints: full rank-12 cubic system, full rank-7 grading, tr(PK) obstruction PASS')


trace_pair_obstruction()
