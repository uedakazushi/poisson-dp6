"""The two minimal nonproportional P types with K=d_d and L=0.

2026-12-08 / v0.48. Python 3 + SymPy, exact rational arithmetic.
All 24 D,C,H coefficients and all ten pure coefficients precede reduction.
The vertical type is assigned to existing components.  The horizontal
type reduces, by actual coordinate changes and polynomial Poisson families,
to the regular-nilpotent P type and already assigned loci.  Membership of
the regular P type is an independent geometric input, not checked here.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_log_general as g

base, regular = g.base, g.regular
a, b, c, d = base.coords
K = g.projective(q0=1)
PH, PV = g.projective(p0=1), g.projective(q1=1)
f, beta, gamma, ell, e, v, h, x, r, z, j, m, u, w, y, n = s.symbols(
    'f beta gamma ell e v h x r z j m u w y n')


def pure(D, C, H, P, B):
    dd, cc, hh, pp = map(g.field, (D, C, H, P))
    return (g.lie(dd, B), g.lie(g.field(K), B)+g.wedge(dd, g.field(K)),
            g.lie(cc, B)+g.wedge(cc, hh),
            g.lie(pp, B)+g.wedge(dd-hh, pp)+g.wedge(cc, g.field(K)),
            g.lie(hh, B))


def equations(D, C, H, P, B):
    result = list(g.comm(D, C)-H)+list(g.comm(D, H))
    result += list(g.comm(D, P)+g.comm(K, C)-2*K)
    result += list(g.comm(D, K)+g.comm(K, H))
    result += base.coeffs(pure(D, C, H, P, B), (c, d))
    return [s.expand(q) for q in result if q != 0]


def pi_matrix(D, C, H, P, B):
    return regular.pi_matrix(a*D+a*a*K, C+b*H+a*P+a*b*K, B)


def coefficient(q, monomial):
    return s.Poly(s.expand(q), c, d).coeff_monomial(monomial)


def same_span(first, second):
    """Bidirectional equality of rational linear spans of polynomials."""
    first = [s.expand(q) for q in first if q != 0]
    second = [s.expand(q) for q in second if q != 0]
    variables = sorted(set().union(*(q.free_symbols for q in first+second)), key=str)
    polynomials = [s.Poly(q, *variables, domain=s.QQ) for q in first+second]
    monomials = sorted(set().union(*(set(q.monoms()) for q in polynomials)))
    matrix = s.Matrix([[q.coeff_monomial(mon) for mon in monomials] for q in polynomials])
    rank = lambda M: DomainMatrix.from_Matrix(M).convert_to(s.QQ).rank()
    assert rank(matrix[:len(first), :]) == rank(matrix[len(first):, :]) == rank(matrix)


def complete_linear(D, C, H, P, B, parameters):
    DD, ds = g.generic('linear_d')
    CC, cs = g.generic('linear_c')
    HH, hs = g.generic('linear_h')
    pp = pure(DD, CC, HH, P, base.B)
    raw = list(g.comm(DD, P)+g.comm(K, CC)-2*K)
    raw += list(g.comm(DD, K)+g.comm(K, HH))
    raw += base.coeffs([pp[1], pp[3]], (c, d))
    variables = (*ds, *cs, *hs, *base.bs)
    A, rhs = s.linear_eq_to_matrix(raw, variables)
    vector = s.Matrix(g.coefficients(D)+g.coefficients(C)+g.coefficients(H)
        +[coefficient(B, base.B.diff(q)) for q in base.bs])
    columns = vector.jacobian(parameters)
    base.zero(A*vector-rhs)
    assert columns.rank() == len(parameters) == 34-A.rank()


def horizontal_linear():
    A = m-2*ell-j
    D = g.projective(p0=-beta, p1=-v, p2=-2*e,
                     q0=gamma+z+r, q1=m, q2=h)
    C = g.projective(p0=r, p1=A, p2=-v, q0=u, q1=w, q2=m-2)
    H = g.projective(p0=x, p1=y, p2=-2*e, q0=z, q1=j, q2=h)
    B = f+beta*d+e*d*d+gamma*c+v*c*d+ell*c*c
    complete_linear(D, C, H, PH, B,
                    (f, beta, e, gamma, v, ell, h, x, z, j, m, r, u, w, y))
    # All three fields are affine.  [D,C]=H forces trace(H_linear)=0.
    field_residual = g.field(g.comm(D, C)-H)
    base.zero([s.diff(field_residual[0], c)+s.diff(field_residual[1], d)+y+h])
    H = H.subs(y, -h)
    Ad, Ac, Ah = [g.field(M).jacobian((c, d)) for M in (D, C, H)]
    R1, R3 = Ad*Ac-Ac*Ad-Ah, Ad*Ah-Ah*Ad
    base.zero([s.trace(Ah*Ah)+s.trace(Ah*R1)+s.trace(Ac*R3)])
    base.zero(Ah*Ah-(h*h-2*e*j)*s.eye(2))
    qD, _, _, _, qH = pure(D, C, H, PH, B)
    base.zero([coefficient(qH, d*d)-2*e*(h-v),
               coefficient(qH, c*d)-2*e*(j-2*ell),
               coefficient(qD, c*d)-2*e*(m-2*ell)])
    # If e!=0, the three coefficients imply this substitution, after which
    # trace(H^2)=0 and R1[0,1]=0 force 6*e=0.  Hence e=0 at closed points.
    rule = {h: v, j: 2*ell, m: 2*ell}
    base.zero([(R1[0, 1]-s.trace(Ah*Ah)).subs(rule, simultaneous=True)-6*e])
    # e=0 then gives h^2=0, followed by v^2=0.
    base.zero([s.trace(Ah*Ah).subs(e, 0)-2*h*h,
               R1[0, 1].subs({e: 0, h: 0})-v*v])
    print('P=d_c: full 34-variable / 15-parameter linear kernel and affine trace elimination: PASS', flush=True)


def vertical_linear():
    D = g.projective(p0=-beta, p1=-v, q0=r, q1=m, q2=h)
    C = g.projective(p1=x, p3=v+h, q0=u, q1=w, q2=beta-2)
    H = g.projective(p0=x, p1=v+h, q0=z, q1=j, q2=h)
    B = f+beta*d+gamma*c+v*c*d+ell*c*c+n*c**3
    complete_linear(D, C, H, PV, B,
                    (f, beta, gamma, ell, n, v, h, x, r, m, z, j, u, w))
    R1 = g.comm(D, C)-H
    base.zero([3*R1[2, 2]-v+h, R1[0, 1].subs(v, h)+2*h*h])
    D, C, H, B = [q.subs({v: 0, h: 0}) for q in (D, C, H, B)]
    qD, _, qC, _, qH = pure(D, C, H, PV, B)
    base.zero([coefficient(qD, c*c)+3*beta*n,
               coefficient(qH, c*c)-3*x*n,
               coefficient(qC, c**3)-(2*x-beta+2)*n])
    base.zero([coefficient(qC, c**3)-s.Rational(2, 3)*coefficient(qH, c*c)
               -s.Rational(1, 3)*coefficient(qD, c*c)-2*n])
    print('P=c*d_d: full 34-variable / 14-parameter linear kernel; v=h, h^2=0, cubic coefficient=0: PASS', flush=True)


def horizontal_normal():
    A = m-2*ell-j
    D = g.projective(p0=-beta, q0=gamma+z+r, q1=m)
    C = g.projective(p0=r, p1=A, q0=u, q1=w, q2=m-2)
    H = g.projective(p0=x, q0=z, q1=j)
    B = f+beta*d+gamma*c+ell*c*c
    residual = [x-beta*A,
        z*(m-1)-beta*w+(m-2)*gamma-2*r,
        j*(m+1)-2*m*(1-ell), beta*j+x*m,
        beta*(z+r), beta*(m-2*ell), x*gamma+beta*z,
        2*x*ell+beta*j,
        r*(gamma+z)+(beta-x)*u-(A+m-2)*f,
        r*(2*ell+j)+(beta-x)*w-(m-2)*gamma+A*z,
        (A-m+2)*ell+A*j, beta*A+x*(m-2)]
    same_span(equations(D, C, H, PH, B), residual)
    pi = pi_matrix(D, C, H, PH, B)
    same_span(base.coeffs(base.jacobi(pi), base.coords), residual)
    g.globality(pi, (f, beta, gamma, ell, z, j, m, r, u, w, x))
    return D, C, H, B, residual


def vertical_normal():
    D = g.projective(p0=-beta, q0=r, q1=m)
    C = g.projective(p1=x, q0=u, q1=w, q2=beta-2)
    H = g.projective(p0=x, q0=z, q1=j)
    B = f+beta*d+gamma*c+ell*c*c
    residual = [x*(beta-1), z-beta*w+(beta-2)*r,
        j-m*(x-beta+2), beta*j+x*m,
        beta*(r-gamma), beta*(m-2*ell), x*gamma+beta*z,
        2*x*ell+beta*j, (beta-x)*u-(x+beta-2)*f,
        beta*w-(beta-2)*gamma+x*(z-w),
        (x-beta+2)*ell+x*j]
    same_span(equations(D, C, H, PV, B), residual)
    pi = pi_matrix(D, C, H, PV, B)
    same_span(base.coeffs(base.jacobi(pi), base.coords), residual)
    g.globality(pi, (f, beta, gamma, ell, r, m, z, j, u, w, x))
    return D, C, H, B, residual


def move(pi, forward, inverse, scale=1):
    jac = s.Matrix(forward).jacobian(base.coords)
    return (scale*jac*pi*jac.T).subs(dict(zip(base.coords, inverse)), simultaneous=True)


def vertical_membership():
    D, C, H, B, residual = vertical_normal()
    at_zero = {beta: 0, x: 0}
    same_span([q.subs(at_zero) for q in residual],
              [z-2*r, j-2*m, f, gamma, ell])
    pi0 = pi_matrix(D, C, H, PV, B).subs(
        {beta: 0, x: 0, z: 2*r, j: 2*m, f: 0, gamma: 0, ell: 0})
    base.zero(base.jacobi(pi0))
    assert pi0[2, 3] == 0 and pi0[0, 2] == 0 and pi0[1, 2] == 0
    conic = s.Matrix([[f, gamma/2, beta/2], [gamma/2, ell, 0], [beta/2, 0, 0]])
    assert s.factor(conic.det()) == -beta*beta*ell/4
    # beta != 0, ell=0: q_D,q_H give r=gamma,m=j=0,z=-x*gamma/beta.
    # If x=0, this is the full remaining family.
    BB = f+beta*d+gamma*c
    DD = g.projective(p0=-beta, q0=gamma)
    CC = g.projective(q0=(beta-2)*f/beta, q1=(beta-2)*gamma/beta, q2=beta-2)
    pi = pi_matrix(DD, CC, s.zeros(3), PV, BB)
    base.zero([s.cancel(q) for q in base.jacobi(pi)])
    forward = [BB, c, a, b]
    inverse = [c, d, b, (a-f-gamma*b)/beta]
    moved = move(pi, forward, inverse, -1/beta)
    expected = g.six([a, c*c, c*d+b*c+(beta-2)*a/beta, -c, 0, -c/beta])
    base.zero([s.cancel(q) for q in moved-expected])
    # x != 0 forces beta=1; this formula also keeps x=0 and all exceptional values.
    ww = s.symbols('W')
    DD = g.projective(p0=-1, q0=gamma)
    HH = g.projective(p0=x, q0=-x*gamma)
    CC = g.projective(p1=x, q0=ww-f, q1=-(x+1)*gamma, q2=-1)
    BB = f+d+gamma*c
    pi = pi_matrix(DD, CC, HH, PV, BB)
    same_span(base.coeffs(base.jacobi(pi), base.coords), [(x-1)*ww])
    moved = move(pi, [BB, c, a, b], [c, d, b, a-f-gamma*b], -1)
    expected = g.six([a, c*c, c*d+b*c-a+ww, -c, x*(b+d), -c])
    base.zero(moved-expected)
    Q, R = g.projective(p3=1, q0=ww), g.projective(q1=1)
    base.zero(Q*Q+ww*R)
    base.zero(Q**3)
    base.zero(Q*R)
    base.zero(R*Q)
    # W=0 is an independent common-kernel boundary.  W!=0 forces x=1.
    assert s.Matrix.hstack(Q.subs(ww, 0).reshape(9, 1), R.reshape(9, 1)).rank() == 2
    target_basis = s.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, -ww]])
    N = base.E(1, 0)+base.E(2, 1)
    base.zero(target_basis.inv()*Q*target_basis-N)
    base.zero(target_basis.inv()*g.projective(p1=-1, q2=1)*target_basis-s.diag(-1, 0, 1))
    normalized_M0 = target_basis.inv()*(-K)*target_basis
    assert normalized_M0[0, 2] == 0
    print('Vertical P: complete normal residuals; rank two, smooth conic, common-kernel/regular boundary membership inputs: PASS', flush=True)


def horizontal_membership_reduction():
    D, C, H, B, residual = horizontal_normal()
    # beta != 0 and ell=0 imply m=j=x=z=r=0, C=-2B/beta*d_d.
    BB = f+beta*d+gamma*c
    DD = g.projective(p0=-beta, q0=gamma)
    CC = g.projective(q0=-2*f/beta, q1=-2*gamma/beta, q2=-2)
    pi = pi_matrix(DD, CC, s.zeros(3), PH, BB)
    base.zero([s.cancel(q) for q in base.jacobi(pi)])
    moved = move(pi, [a, b+a/beta, c, d], [a, b-a/beta, c, d])
    proportional = pi_matrix(DD, CC, s.zeros(3), (gamma/beta)*K, BB)
    base.zero([s.cancel(q) for q in moved-proportional])
    # beta=0 gives x=0.  If T has constant coefficients, j=m.
    fixed = {beta: 0, x: 0, j: m}
    core = [m*(m-1+2*ell), ell*(2-2*ell-3*m)]
    same_span([residual[2].subs(fixed), residual[10].subs(fixed)], core)
    solutions = s.solve_poly_system(core, m, ell)
    assert set(solutions) == {(0, 0), (0, 1), (1, 0), (s.Rational(1, 2), s.Rational(1, 4))}
    branch_data = [((0, 0), [gamma, z+2*r, f-r*r]),
                   ((0, 1), [r+gamma, z, f-gamma*gamma/4]),
                   ((1, 0), [gamma, r, f]),
                   ((s.Rational(1, 2), s.Rational(1, 4)), [r+gamma, z-gamma, f-gamma*gamma])]
    for (mm, ll), expected in branch_data:
        branch = {beta: 0, x: 0, j: mm, m: mm, ell: ll}
        g.same_ideal([q.subs(branch, simultaneous=True) for q in residual], expected,
                     (f, gamma, z, r, u, w))
    print('Horizontal P: exact twelve residuals, beta!=0 proportional-P reduction, and all four constant-T branches: PASS', flush=True)


def horizontal_bridges():
    tau, R = s.symbols('tau R')
    X = c+R
    families = [
        (g.projective(q0=tau*R, q1=tau),
         g.projective(p0=(tau-2)*R, p1=tau-2, q0=u, q1=w, q2=tau-2),
         s.zeros(3), X*X),
        (g.projective(q0=R, q1=1),
         g.projective(p0=-tau*R, p1=-tau, q0=u, q1=w, q2=-1),
         g.projective(q0=(1-tau)*R, q1=1-tau), tau*X*X),
        (g.projective(q0=-R, q1=tau),
         g.projective(p0=R, p1=-tau, q0=u, q1=w, q2=tau-2),
         g.projective(q0=-2*(1-tau)*R, q1=2*tau*(1-tau)), (R-tau*c)**2)]
    for DD, CC, HH, BB in families:
        pi = pi_matrix(DD, CC, HH, PH, BB)
        base.zero(equations(DD, CC, HH, PH, BB))
        base.zero(base.jacobi(pi))
        g.globality(pi, (tau, R, u, w))
    slopes = [coefficient(g.field(DD-HH)[1], c) for DD, CC, HH, _ in families]
    base.zero([slopes[0]-tau, slopes[1]-tau, slopes[2]-tau*(2*tau-1)])
    # The special parameters cover the four constant-T branches in their entirety.
    D, C, H, B, _ = horizontal_normal()
    targets = [
        {beta: 0, x: 0, m: 0, j: 0, ell: 1, gamma: 2*R, r: -2*R, z: 0, f: R*R},
        {beta: 0, x: 0, m: 1, j: 1, ell: 0, gamma: 0, r: 0, z: R, f: 0},
        {beta: 0, x: 0, m: 0, j: 0, ell: 0, gamma: 0, r: R, z: -2*R, f: R*R},
        {beta: 0, x: 0, m: s.Rational(1, 2), j: s.Rational(1, 2), ell: s.Rational(1, 4),
         gamma: -R, r: R, z: -R, f: R*R}]
    for index, value, target in zip((0, 1, 2, 2), (0, 0, 0, s.Rational(1, 2)), targets):
        actual = pi_matrix(*families[index][:3], PH, families[index][3]).subs(tau, value)
        wanted = pi_matrix(D, C, H, PH, B).subs(target, simultaneous=True)
        base.zero(actual-wanted)
    # If T=(t0+t1*c)*d_d with t1!=0, the following actual coordinate change
    # gives K=d_d and P=d_c+c*d_d, without any source-dependent target map.
    t0, t1 = s.symbols('t0 t1')
    DD, _ = g.generic('bridge_d')
    CC, _ = g.generic('bridge_c')
    TT = g.projective(q0=t0, q1=t1)
    HH = DD-TT
    pi = pi_matrix(DD, CC, HH, PH, base.B)
    moved = move(pi, [t1*a, b+a+t0, t1*c, t1*d],
                 [a/t1, b-a/t1-t0, c/t1, d/t1])
    target = s.diag(1, t1, t1)
    DD1, HH1, CC1 = [target*M*target.inv() for M in (DD, HH, CC-t0*HH)]
    BB1 = t1*t1*base.B.subs({c: c/t1, d: d/t1}, simultaneous=True)
    expected = pi_matrix(DD1, CC1, HH1, g.projective(p0=1, q1=1), BB1)
    base.zero([s.cancel(q) for q in moved-expected])
    print('Three universal polynomial Poisson bridges cover all four constant-T branches: PASS', flush=True)
    print('Actual global shear/translation/scales normalize nonconstant T to regular P: PASS', flush=True)


def main():
    horizontal_linear()
    vertical_linear()
    vertical_membership()
    horizontal_membership_reduction()
    horizontal_bridges()
    print('Both minimal P inputs completely reduced; regular-P membership remains a separate theorem input.')


if __name__ == '__main__':
    main()
