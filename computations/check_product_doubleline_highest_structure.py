"""Nilpotent highest pencil and exclusion of the independent common-kernel type.

2026-12-08 / v0.47. Python 3 + SymPy, exact polynomial arithmetic over QQ.
The trace and shear identities are universal in all 48 mixed coefficients.
The common-kernel calculation starts with all ten pure coefficients and checks
that the displayed 12-parameter linear slice is exhaustive.  No Groebner basis,
numerical specialization, or assumption [K,L]=0 is used.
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


def main():
    universal_pencil()
    common_kernel()
    common_image_vertical_pure()


if __name__ == '__main__':
    main()
