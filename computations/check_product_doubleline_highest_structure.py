"""Nilpotent highest pencil, common-kernel exclusion, common-image exhaustion.

2026-12-08 / v0.47. Python 3 + SymPy, exact polynomial arithmetic over QQ.
The trace and shear identities are universal in all 48 mixed coefficients.
The common-kernel calculation starts with all ten pure coefficients and checks
that the displayed 12-parameter linear slice is exhaustive.  No Groebner basis,
numerical specialization, or assumption [K,L]=0 is used.  The full common-image
linear slice, legal projective normalizations, and all three contradictions
for nonzero products of linear pure factors are checked without specializing
the residual parameters.  Membership for the remaining pure types uses the
geometric theorems cited in the manuscript.
"""
import sympy as s
import check_product_doubleline_log_general as general

base, regular = general.base, general.regular
a, b, c, d = base.coords
comm, field = general.comm, general.field
lie, wedge = general.lie, general.wedge


def flat(C, D, H, P, K, L):
    return (comm(D, C)-H, comm(D, P)+comm(K, C)-2*K,
            comm(D, H)+comm(L, C)-2*L, comm(K, P),
            comm(D, K)+comm(K, H)+comm(L, P),
            comm(D, L)+comm(L, H))


def pure(C, D, H, P, K, L, B):
    cc, dd, hh, pp, kk, ll = map(field, (C, D, H, P, K, L))
    return (lie(dd, B)+wedge(cc, ll),
            lie(kk, B)+wedge(dd, kk)+wedge(pp, ll),
            lie(ll, B)+wedge(hh, ll),
            lie(cc, B)+wedge(cc, hh),
            lie(pp, B)+wedge(dd-hh, pp)+wedge(cc, kk),
            lie(hh, B)+2*wedge(cc, ll))


def bracket(v, w):
    return (w.jacobian((c, d))*v-v.jacobian((c, d))*w).applyfunc(s.expand)


def coefficient(F, monomial):
    return s.Poly(s.expand(F), c, d).coeff_monomial(monomial)


def universal_pencil():
    C, D, H, P, K, L = [general.generic(z)[0] for z in ('c', 'd', 'h', 'p', 'k', 'l')]
    F = flat(C, D, H, P, K, L)
    base.zero([2*s.trace(K*K)+s.trace(K*F[1])+s.trace(D*F[3]),
               2*s.trace(K*K*K)+s.trace(K*K*F[1])
               +s.trace(D*(F[3]*K+K*F[3]))])
    t = s.symbols('t')
    transformed = (C, D, H, P+t*(D-H), K-t*L, L)
    moved = flat(*transformed)
    expected = (F[0], F[1]-t*F[2], F[2],
                F[3]-t*F[4]+t*t*F[5], F[4]-2*t*F[5], F[5])
    for x, y in zip(moved, expected):
        base.zero(x-y)
    Q = pure(C, D, H, P, K, L, base.B)
    moved_Q = pure(*transformed, base.B)
    expected_Q = (Q[0], Q[1]-t*Q[2], Q[2], Q[3],
                  Q[4]+t*(Q[0]-Q[5]), Q[5])
    base.zero([x-y for x, y in zip(moved_Q, expected_Q)])
    U, V = a*D+a*a*K+a*b*L, C+b*H+a*P+a*b*K+b*b*L
    pi = regular.pi_matrix(U, V, base.B)
    jacobian = s.Matrix([a, b+t*a, c, d]).jacobian(base.coords)
    moved_pi = (jacobian*pi*jacobian.T).subs(b, b-t*a)
    C1, D1, H1, P1, K1, L1 = transformed
    expected_pi = regular.pi_matrix(a*D1+a*a*K1+a*b*L1,
                                     C1+b*H1+a*P1+a*b*K1+b*b*L1,
                                     base.B)
    base.zero(moved_pi-expected_pi)
    print('Universal trace identities and legal source shear, including all pure equations: PASS', flush=True)


def common_kernel():
    K, L = base.E(1, 0), base.E(2, 0)
    D0, ds = general.generic('D')
    H0, hs = general.generic('H')
    P0, ps = general.generic('P')
    F0 = flat(s.zeros(3), D0, H0, P0, K, L)
    Q0 = pure(s.zeros(3), D0, H0, P0, K, L, base.B)
    equations = list(F0[3])+list(F0[4])+list(F0[5])
    equations += base.coeffs([Q0[1], Q0[2]], (c, d))
    variables = tuple(ds)+tuple(hs)+tuple(ps)+tuple(base.bs)
    A, rhs = s.linear_eq_to_matrix(equations, variables)
    assert rhs == s.zeros(rhs.rows, 1)
    b0, b1, b2, b4, b5, b7, u, h, p, q, r, t = parameters = s.symbols(
        'b0 b1 b2 b4 b5 b7 u h p q r t')
    B = b0+b1*d+b2*d*d+b4*c+b5*c*d+b7*c*c
    D = general.projective(p0=u, p1=q-b5, p2=-2*b2,
                           q0=b4+p, q1=2*b7, q2=b5+q)
    H = general.projective(p0=-b1, p1=-b5, p2=-2*b2,
                           q0=h, q1=2*b7-t, q2=b5+q)
    P = general.projective(p0=p, p2=q, q0=r, q2=t)
    vector = s.Matrix(general.coefficients(D)+general.coefficients(H)
                      +general.coefficients(P)
                      +[coefficient(B, base.B.diff(x)) for x in base.bs])
    columns = vector.jacobian(parameters)
    assert A.rank() == 22 and columns.rank() == 12 and len(variables) == 34
    base.zero(A*columns)
    print('Common kernel: all 34 variables reduce to the displayed 12-parameter linear kernel: PASS', flush=True)

    dd, hh, pp, kk, ll = map(field, (D, H, P, K, L))
    cc = s.Matrix([-lie(dd, B), lie(pp, B)+wedge(dd-hh, pp)])
    # These are precisely the solutions of q_D=q_P=0 when K=dc and L=dd.
    base.zero([lie(dd, B)+wedge(cc, ll),
               lie(pp, B)+wedge(dd-hh, pp)+wedge(cc, kk)])
    assert all(s.Poly(x, c, d).total_degree() <= 2 for x in cc)
    globality = [coefficient(cc[0], d*d), coefficient(cc[1], c*c),
                 coefficient(cc[0], c*c)-coefficient(cc[1], c*d),
                 coefficient(cc[0], c*d)-coefficient(cc[1], d*d)]
    base.zero([x-y for x, y in zip(globality,
                                  (0, -b7*t, -2*b7*q, -b2*t-b5*q))])
    cc_affine = s.Matrix([sum(coefficient(f, m)*m for m in (s.S.One, c, d)) for f in cc])
    base.zero(cc-cc_affine-s.Matrix([0, -b7*t*c*c+2*b7*q*c*d+(b2*t+b5*q)*d*d]))
    F1_affine = bracket(dd, cc_affine)+hh
    base.zero([s.diff(F1_affine[0], c)+s.diff(F1_affine[1], d)-q])
    # Hence projectivity and [D,C]=H imply q=0.
    F2 = bracket(dd, pp)+bracket(kk, cc)+2*kk
    f = 1+b2*r-b7*(b1+u)
    base.zero([coefficient(F2[0], 1).subs(q, 0)-2*f,
               t*f-r*(b2*t)+(b1+u)*(b7*t)-t])
    # Projectivity gives b2*t=b7*t=0, so f=0 forces t=0.
    F1 = bracket(dd, cc)+hh
    F1_qt = F1.subs({q: 0, t: 0})
    base.zero([coefficient(F1_qt[0], c)-b5*(2*f-3)])
    # Therefore b5=0, without any nonvanishing assumption.
    specialization = {q: 0, t: 0, b5: 0}
    X, Y = b7*(b1+u), b2*r
    e1, e2 = b2*(2*X+2*Y-1), b7*(2*X+2*Y+1)
    e3, e4 = b7*(3*X+Y), b2*(X+3*Y)
    pure_C = lie(cc, B)+wedge(cc, hh)
    base.zero([coefficient(F1[0].subs(specialization), d)-2*e1,
               coefficient(F1[1].subs(specialization), c)-2*e2,
               coefficient(pure_C.subs(specialization), c*c)+2*e3,
               coefficient(pure_C.subs(specialization), d*d)-2*e4])
    # A short explicit unit certificate for the final five equations.
    z = b1+u
    certificate = (f+(r+s.Rational(4, 3)*z*r*b7)*e1
                   +(z-s.Rational(4, 3)*z*r*b2)*e2
                   -s.Rational(2, 3)*z*e3-s.Rational(2, 3)*r*e4)
    base.zero([certificate-1])
    print('Common kernel: projectivity, divergence, five residuals, and explicit unit certificate: PASS', flush=True)


def common_image_vertical_pure():
    """If B_c=0 in the common-image normal form, then B=0 and rank pi=2."""
    K, L = base.E(1, 0), base.E(1, 2)
    D0, ds = general.generic('D')
    H0, hs = general.generic('H')
    P0, ps = general.generic('P')
    fs = s.symbols('f0:4')
    B = sum(fs[i]*d**i for i in range(4))
    F0 = flat(s.zeros(3), D0, H0, P0, K, L)
    Q0 = pure(s.zeros(3), D0, H0, P0, K, L, B)
    equations = list(F0[3])+list(F0[4])+list(F0[5])
    equations += base.coeffs([Q0[1], Q0[2]], (c, d))
    variables = tuple(ds)+tuple(hs)+tuple(ps)+fs
    A, rhs = s.linear_eq_to_matrix(equations, variables)
    assert rhs == s.zeros(rhs.rows, 1)
    alpha, beta, h, u, v, p, q, r, z = parameters = s.symbols('alpha beta h u v p q r z')
    H = general.projective(p0=alpha, p1=h, p2=beta)
    D = general.projective(p0=alpha+u, p1=h-r, p2=beta+v, p4=-z, q2=-r)
    P = general.projective(p0=p, p2=q, q0=r, q2=z)
    vector = s.Matrix(general.coefficients(D)+general.coefficients(H)
                      +general.coefficients(P)+list(fs))
    columns = vector.jacobian(parameters+fs)
    assert A.rank() == 15 and columns.rank() == 13 and len(variables) == 28
    base.zero(A*columns)
    dd, hh, pp, kk, ll = map(field, (D, H, P, K, L))
    x0, x1, x2, x3, x4, y0, y1, y2 = s.symbols('x0 x1 x2 x3 x4 y0 y1 y2')
    cc0 = field(general.projective(x0, x1, x2, x3, x4, y0, y1, y2))
    qH0 = lie(hh, B)+2*wedge(cc0, ll)
    base.zero([qH0+h*B+2*d*cc0[1],
               s.diff(qH0, c)+2*d*(y1+x3*d)])
    # q_H=0 implies y1=x3=0, hence C_d depends on d alone.
    cc = cc0.subs({y1: 0, x3: 0})
    qP = lie(pp, B)+wedge(dd-hh, pp)+wedge(cc, kk)
    base.zero([s.Poly(qP, c).coeff_monomial(c)+(r+z*d)**2])
    # Thus (r+z*d)^2=0, and r=z=0 at every complex closed point.
    dd, pp = [M.subs({r: 0, z: 0}) for M in (dd, pp)]
    qD = lie(dd, B)+wedge(cc, ll)
    qH = lie(hh, B)+2*wedge(cc, ll)
    base.zero([qD+h*B+d*cc[1], qH-qD+d*cc[1]])
    # Therefore C_d=0 and h*B=0.
    cc = cc.subs({y0: 0, y2: 0, x4: 0})
    R2 = bracket(dd, pp)+bracket(kk, cc)+2*kk
    qC = lie(cc, B)+wedge(cc, hh)
    base.zero([qC+B*R2[0]+pp[0]*h*B-2*B])
    # The last identity forces B=0, and every target field is vertical.
    assert all(M[1] == 0 for M in (dd, hh, pp, cc, kk, ll))
    UU = a*dd+a*a*kk+a*b*ll
    VV = cc+b*hh+a*pp+a*b*kk+b*b*ll
    assert wedge(UU, VV) == 0
    print('Common image with B_c=0: complete linear slice, B=0, and rank-two membership: PASS', flush=True)



def coefficient_c(F,n): return s.Poly(s.expand(F),c).coeff_monomial(c**n)

def common_image_full_linear():
    K, L = base.E(1, 0), base.E(1, 2)
    D0,ds=general.generic('D');H0,hs=general.generic('H');P0,ps=general.generic('P')
    FF=flat(s.zeros(3),D0,H0,P0,K,L);QQ=pure(s.zeros(3),D0,H0,P0,K,L,base.B)
    equations=list(FF[3])+list(FF[4])+list(FF[5])+base.coeffs([QQ[1],QQ[2]],(c,d))
    variables=tuple(ds)+tuple(hs)+tuple(ps)+tuple(base.bs)
    M,rhs=s.linear_eq_to_matrix(equations,variables)
    fs=s.symbols('f0:4');gs=s.symbols('g0:3');js=s.symbols('j0:2')
    alpha,beta,h,u,v,p,q,r,z=par=s.symbols('alpha beta h u v p q r z')
    F=sum(fs[i]*d**i for i in range(4));G=sum(gs[i]*d**i for i in range(3));J=js[0]+js[1]*d
    B=F+c*G+c*c*J
    H=general.projective(p0=alpha,p1=h,p2=beta,p3=2*js[1],p4=gs[2],q0=gs[0],q1=2*js[0],q2=gs[1])
    E=general.projective(p0=u,p1=-r,p2=v,p4=-z,q2=-r)
    D=H+E;P=general.projective(p0=p,p2=q,q0=r,q2=z)
    vector=s.Matrix(general.coefficients(D)+general.coefficients(H)+general.coefficients(P)
                    +[s.Poly(B,c,d).coeff_monomial(base.B.diff(x)) for x in base.bs])
    cols=vector.jacobian(fs+gs+js+par)
    assert rhs==s.zeros(rhs.rows,1) and M.rank()==16 and cols.rank()==18
    base.zero(M*cols)
    # A legal source translation removes the constant first component p of P.
    C,_=general.generic('C');tau=s.symbols('tau')
    UU=a*D+a*a*K+a*b*L;VV=C+b*H+a*P+a*b*K+b*b*L
    pi=regular.pi_matrix(UU,VV,B)
    moved=pi.subs(b,b-tau)
    transformed=regular.pi_matrix(a*(D-tau*L)+a*a*K+a*b*L,
                  C-tau*H+tau*tau*L+b*(H-2*tau*L)+a*(P-tau*K)+a*b*K+b*b*L,B)
    base.zero(moved-transformed)
    print('All 34-variable linear conditions: rank 16, full 18-parameter model; legal P normalization PASS',flush=True)

def common_image_target_normalization():
    kk, ll = s.Matrix([1, 0]), s.Matrix([d, 0])
    mu=s.symbols('mu')
    j=s.symbols('j',nonzero=True)
    change=s.Matrix([c/(1+mu*d),d/(1+mu*d)])
    Jac=change.jacobian((c,d));inverse={c:c/(1-mu*d),d:d/(1-mu*d)}
    movedK=(Jac*kk).subs(inverse,simultaneous=True)
    movedL=(Jac*ll).subs(inverse,simultaneous=True)
    base.zero((movedK-s.Matrix([1-mu*d,0])).applyfunc(s.factor));base.zero((movedL-ll).applyfunc(s.factor))
    movedB=(Jac.det()*j*(1+mu*d)*c*c).subs(inverse,simultaneous=True)
    base.zero([s.factor(movedB-j*c*c)])
    fs=s.symbols('f0:4')
    F=sum(fs[i]*d**i for i in range(4))
    movedF=s.factor((Jac.det()*F).subs(inverse,simultaneous=True))
    expectedF=sum(fs[i]*d**i*(1-mu*d)**(3-i) for i in range(4))
    base.zero([s.factor(Jac.det()-(1+mu*d)**-3),s.factor(movedF-expectedF)])
    assert s.Poly(s.expand(expectedF),d).degree()<=3
    ell0,ell1=s.symbols('ell0 ell1')
    shift=s.Matrix([c+ell0+ell1*d,d]).jacobian((c,d))
    base.zero(shift*kk-kk);base.zero(shift*ll-ll)
    # The previously checked source shear with parameter -mu restores K.
    base.zero((movedK+mu*movedL-kk).applyfunc(s.factor))
    print('Target projective Mobius map and source shear normalize nonzero constant J PASS',flush=True)

def common_image_linear_c():
    g0,g1,g2,alpha,beta,h,u,v,q,r,z=s.symbols('g0 g1 g2 alpha beta h u v q r z')
    G=g0+g1*d+g2*d*d;A=alpha+beta*d;U=u+v*d;S=q*d;T=r+z*d;B=c*G
    H=s.Matrix([A+(h+g2*d)*c,G]);E=s.Matrix([U-T*c,-d*T]);D=H+E;P=s.Matrix([S,T])
    Cd=lie(P,B)+wedge(E,P)
    Q=T*s.diff(G,d)-z*G-T*T;R=(r+2*z*d)*G-d*T*s.diff(G,d)
    A0=S*(G+d*T)+U*T
    base.zero([Cd-A0-c*Q,lie(H,B)-A*G,lie(E,B)-U*G-c*R,
          R+d*Q-T*(G-d*T),d*A0+U*G-(U+d*S)*(G+d*T)])
    # q_H forces Q=0; 2q_D-q_H forces A=-2U and R=0 if G != 0.
    # Then G+dT cannot vanish; U=-dS implies U=S=0 because S=q*d.
    C=s.Matrix(s.symbols('x0 x1 x2'))
    C=s.Matrix([C[0]+C[1]*c+C[2]*d,0])
    DD=D.subs({u:0,v:0,q:0,alpha:0,beta:0});HH=H.subs({alpha:0,beta:0})
    base.zero([(bracket(DD,C)+HH)[1]-G])
    print('B=cG(d), G nonzero: coefficient identities force C_d=0 and flat residual G=0 PASS',flush=True)

def common_image_constant_J():
    kk = s.Matrix([1, 0])
    j=s.symbols('j',nonzero=True)
    f0,f1,f2,f3,alpha,beta,u,v,q,r=s.symbols('f0 f1 f2 f3 alpha beta u v q r')
    F=f0+f1*d+f2*d*d+f3*d**3;A=alpha+beta*d;U=u+v*d;S=q*d;B=F+j*c*c
    hh,zz=s.symbols('hh zz')
    Hraw=s.Matrix([A+hh*c,2*j*c]);Eraw=s.Matrix([U-(r+zz*d)*c,-d*(r+zz*d)])
    Praw=s.Matrix([S,r+zz*d])
    base.zero([coefficient_c(lie(Hraw,B),2)-j*hh,
          coefficient_c(lie(Praw,B)+wedge(Eraw,Praw),2)+j*zz])
    # Projective C has no c^2 term in its second component; hence hh=zz=0.
    H=s.Matrix([A,2*j*c]);E=s.Matrix([U-r*c,-r*d]);D=H+E;P=s.Matrix([S,r])
    Cd=lie(P,B)+wedge(E,P)
    A0=r*(d*S+s.diff(F,d)+U);A1=2*j*S-r*r
    base.zero([Cd-A0-c*A1,lie(H,B)-2*j*c*(A+s.diff(F,d)),
          lie(E,B)-2*j*U*c-r*(2*F-d*s.diff(F,d))])
    # q_H: A0=0 and j(A+F')=d*A1.  q_D: 2j U+d*A1=0.
    # U is affine: q=u=0, U=r^2*d/(2j), A+F'=-r^2*d/j.
    U=r*r*d/(2*j);S=0
    D=s.Matrix([A+U-r*c,2*j*c-r*d]);H=s.Matrix([A,2*j*c]);P=s.Matrix([0,r])
    x0,x1,x2=s.symbols('x0 x1 x2');C=s.Matrix([x0+x1*c+x2*d,-r*r*c])
    R1=bracket(D,C)+H;R2=bracket(D,P)+bracket(kk,C)+2*kk
    Z=r*(beta+r*r/(2*j))
    base.zero([R2[0]-(x1+2-Z),coefficient_c(R1[1],1)-2*j*(1-x1)])
    # The differentiated pure conditions imply Z=0 without dividing by r.
    pureA=A+s.diff(F,d)+r*r*d/j
    pure0=r*(s.diff(F,d)+r*r*d/(2*j))
    base.zero([r*s.diff(pureA,d)-s.diff(pure0,d)-Z,
          2*j*R2[0]+coefficient_c(R1[1],1)+2*j*Z-6*j])
    print('B=j*c^2+F(d), j nonzero: exact residual identity 6*j=0 PASS',flush=True)

def common_image_linear_J():
    kk = s.Matrix([1, 0])
    j=s.symbols('j',nonzero=True)
    f0,f1,f2,f3,alpha,beta,u,v,q,z=s.symbols('f0 f1 f2 f3 alpha beta u v q z')
    F=f0+f1*d+f2*d*d+f3*d**3;A=alpha+beta*d;U=u+v*d;B=F+j*d*c*c
    hh,rr=s.symbols('hh rr')
    Hraw=s.Matrix([A+hh*c+2*j*c*c,2*j*d*c])
    Eraw=s.Matrix([U-(rr+z*d)*c,-d*(rr+z*d)]);Praw=s.Matrix([q*d,rr+z*d])
    base.zero([coefficient_c(lie(Hraw,B),2)-j*hh*d,
          coefficient_c(lie(Praw,B)+wedge(Eraw,Praw),2)-j*rr])
    # Projectivity and q_H therefore force hh=rr=0.
    H=s.Matrix([A+2*j*c*c,2*j*d*c]);E=s.Matrix([U-z*d*c,-z*d*d]);D=H+E;P=s.Matrix([q*d,z*d])
    Cd=lie(P,B)+wedge(E,P)
    A0=z*(q*d**3+d*s.diff(F,d)-F+d*U)
    base.zero([Cd-A0-(2*j*q-z*z)*d*d*c,
          coefficient_c(lie(H,B),0)])
    # C is projective, so 2j*q=z^2. q_H then forces A0=0, hence C_d=0.
    x0,x1,x2=s.symbols('x0 x1 x2');C=s.Matrix([x0+x1*c+x2*d,0])
    R1=bracket(D,C)+H
    base.zero([R1[1]-2*j*d*(c-C[0])])
    # R1=0 forces C=(c,0), while the constant term of R2 is then 3.
    C=s.Matrix([c,0]);R2=bracket(D,P)+bracket(kk,C)+2*kk
    base.zero([R2[0].subs({c:0,d:0})-3])
    print('B=j*d*c^2+F(d), j nonzero: projectivity plus flat constant residual 3=0 PASS',flush=True)


def main():
    universal_pencil()
    common_kernel()
    common_image_vertical_pure()
    common_image_full_linear()
    common_image_target_normalization()
    common_image_linear_c()
    common_image_constant_J()
    common_image_linear_J()


if __name__ == '__main__':
    main()
