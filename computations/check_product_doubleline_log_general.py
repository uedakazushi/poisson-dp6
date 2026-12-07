"""All Jordan types in the affine zero double-line boundary.

2026-12-08 / v0.44. Python 3 + SymPy; exact arithmetic over QQ.
This checks the necessary-and-sufficient equations with every invariant
pure coefficient retained, and universal global Poisson deformations for
the mixed Jordan and regular nilpotent types.  The minimal nilpotent
equations are complete, but their component membership is only partial.
No assertion about a full local ring or a nonreduced Jordan stratum is made.
"""
import sympy as s
import check_product_doubleline_log_semisimple as previous

base, regular, engine = previous.base, previous.regular, previous.engine
a, b, c, d = base.coords
field, lie = previous.field, previous.lie


def comm(M, N):
    return M*N-N*M


def wedge(v, w):
    return s.expand(v[0]*w[1]-v[1]*w[0])


def six(values):
    M = s.zeros(4)
    for ij, value in zip(engine.PAIRS, values):
        M[ij], M[ij[::-1]] = value, -value
    return M


def projective(p0=0, p1=0, p2=0, p3=0, p4=0,
               q0=0, q1=0, q2=0):
    """The field (p0+p1*c+p2*d+p3*c*c+p4*c*d,
    q0+q1*c+q2*d+p3*c*d+p4*d*d), represented in sl3."""
    return s.Matrix([[-p1-q2, -3*p3, -3*p4],
                     [3*p0, 2*p1-q2, 3*p2],
                     [3*q0, 3*q1, 2*q2-p1]])/3


def generic(prefix):
    z = s.symbols(prefix+'0:8')
    return sum((t*M for t, M in zip(z, base.target)), s.zeros(3)), z


def span_is_kernel(equations, variables, candidates, vector):
    """Check a displayed parametrization spans a full linear kernel."""
    A, rhs = s.linear_eq_to_matrix(equations, variables)
    assert rhs == s.zeros(rhs.rows, 1)
    columns = s.Matrix.hstack(*[s.Matrix(vector(v)) for v in candidates])
    assert columns.rank() == len(candidates) == len(variables)-A.rank()
    for value in candidates:
        rule = dict(zip(variables, vector(value)))
        base.zero([q.subs(rule, simultaneous=True) for q in equations])


def coefficients(M):
    """Coordinates in the same eight target matrices, without specialization."""
    A = s.Matrix.hstack(*[s.Matrix(v).reshape(9, 1) for v in base.target])
    return list(A.gauss_jordan_solve(s.Matrix(M).reshape(9, 1))[0])


def linear_completeness(D, C, cs, P, ps, B, bs):
    M, z = generic('z')
    span_is_kernel(list(comm(D, comm(D, M))), z,
                   [C.diff(t) for t in cs], coefficients)
    span_is_kernel(list(comm(D, M)), z,
                   [P.diff(t) for t in ps], coefficients)
    A, rhs = s.linear_eq_to_matrix(
        base.coeffs([lie(field(D), base.B)], (c, d)), base.bs)
    assert rhs == s.zeros(rhs.rows, 1)
    assert 10-A.rank() == len(bs)
    vectors = []
    for t in bs:
        polynomial = s.Poly(B.diff(t), c, d)
        vectors.append(s.Matrix([polynomial.coeff_monomial(base.B.diff(x))
                                 for x in base.bs]))
        assert lie(field(D), B.diff(t)) == 0
    assert s.Matrix.hstack(*vectors).rank() == len(bs)


def same_ideal(actual, expected, variables):
    G = s.groebner(actual, *variables, domain=s.QQ)
    H = s.groebner(expected, *variables, domain=s.QQ)
    assert all(G.reduce(q)[1] == 0 for q in expected)
    assert all(H.reduce(q)[1] == 0 for q in actual)


def pure_equations(D, C, P, B):
    H = comm(D, C)
    return base.coeffs([
        lie(field(H), B),
        lie(field(C), B)+wedge(field(C), field(H)),
        lie(field(P), B)+wedge(field(D-H), field(P))], (c, d))


def general_identity():
    D, _ = generic('j')
    C, _ = generic('k')
    H, _ = generic('l')
    P, _ = generic('m')
    pi = regular.pi_matrix(a*D, C+b*H+a*P, base.B)
    flat = a*(H-comm(D, C))-a*b*comm(D, H)-a*a*comm(D, P)
    expected = list(field(flat))+[
        a*lie(field(D), base.B),
        lie(field(C), base.B)+wedge(field(C), field(H))
        +b*lie(field(H), base.B)
        +a*(lie(field(P), base.B)+wedge(field(D-H), field(P)))]
    base.zero([u-v for u, v in zip(base.jacobi(pi), expected)])
    t = s.symbols('t')
    change = s.Matrix([a, b-t*a, c, d]).jacobian(base.coords)
    moved = (change*pi*change.T).subs(b, b+t*a)
    normal = regular.pi_matrix(a*D, C+b*H+a*(P-t*(D-H)), base.B)
    base.zero(moved-normal)
    scaling = s.diag(1, t, 1, 1)
    moved = (scaling*pi*scaling.T/t).subs(b, b/t)
    normal = regular.pi_matrix(a*D/t, C+b*H/t+a*P, base.B/t)
    base.zero(moved-normal)
    print('Full Jacobi identity, source shear, and all coefficient ratios under scaling: PASS', flush=True)


def mixed_jordan():
    u, v, w, p, q, beta = s.symbols('u v w p q beta')
    D = projective(p1=1, q0=1)
    C = projective(p1=u, q0=w, q2=v)
    P = projective(p1=p, q0=q)
    B = beta*c
    linear_completeness(D, C, (u, v, w), P, (p, q), B, (beta,))
    H = comm(D, C)
    base.zero(field(H)-s.Matrix([0, -v]))
    same_ideal(pure_equations(D, C, P, B),
               [v*(beta+u), q-(v+1)*p], (u, v, w, p, q, beta))
    eps = s.symbols('eps')
    # This is the entire beta=-u branch, with no exclusions at u,v,w=0.
    bridge = six([a*(1+eps*b), a*c, a*(1-eps*d),
                  u*c*(1+eps*b), v*d+w+b*v*(eps*d-1),
                  -u*c*(1-eps*d)])
    base.zero(base.jacobi(bridge))
    base.zero(bridge.subs(eps, 0)-regular.pi_matrix(a*D, C+b*H, -u*c))
    globality(bridge, (eps, u, v, w))
    # The v=0 branch has commuting fields, arbitrary beta, and P=pD.
    C0 = C.subs(v, 0)
    bridge0 = regular.pi_matrix(a*D, (1+eps*b)*C0, beta*c)
    bridge0[0, 1], bridge0[1, 0] = a*(1+eps*b), -a*(1+eps*b)
    base.zero(base.jacobi(bridge0))
    globality(bridge0, (eps, u, w, beta))
    print('Mixed Jordan: complete invariant slice and both universal triangle deformations: PASS', flush=True)


def regular_nilpotent():
    u, v, r, h, p, q, beta, gamma = s.symbols('u v r h p q beta gamma')
    D = projective(p0=1, q1=1)
    C = projective(p0=u, p1=h, q0=r, q1=v, q2=2*h)
    P = projective(p0=p, q0=q, q1=p)
    B = beta+gamma*(c*c-2*d)
    linear_completeness(D, C, (u, v, r, h), P, (p, q), B, (beta, gamma))
    H = comm(D, C)
    base.zero(field(H)-s.Matrix([-h, u-v-h*c]))
    expected = [gamma*(u-v), h*(gamma+h),
                -3*beta*h-2*gamma*r+h*r+u*(u-v),
                (1+h-2*gamma)*q+(u-v)*p]
    same_ideal(pure_equations(D, C, P, B), expected,
               (u, v, r, h, p, q, beta, gamma))
    # The conic beta*x0^2+gamma*x1^2-2*gamma*x0*x2 is smooth for gamma != 0.
    assert s.det(s.Matrix([[beta, 0, -gamma], [0, gamma, 0], [-gamma, 0, 0]])) == -gamma**3
    eps = s.symbols('eps')
    bridge = six([a*(1+eps*b), a*(1+eps*c), a*c, 0,
                  r+v*c+b*(eps*r-v), beta*(1+eps*c)])
    base.zero(base.jacobi(bridge))
    base.zero(bridge.subs(eps, 0)-regular.pi_matrix(
        a*D, projective(q0=r, q1=v)-b*v*base.E(2, 0), beta))
    globality(bridge, (eps, v, r, beta))
    # The other gamma=h=0 branch is u=v, H=0, P=pD.
    C0 = C.subs({h: 0, v: u})
    bridge0 = regular.pi_matrix(a*D, (1+eps*b)*C0, beta)
    bridge0[0, 1], bridge0[1, 0] = a*(1+eps*b), -a*(1+eps*b)
    base.zero(base.jacobi(bridge0))
    globality(bridge0, (eps, u, r, beta))
    print('Regular nilpotent: complete four-equation slice, conic test, both triangle deformations: PASS', flush=True)


def minimal_nilpotent():
    q0, q1, q2, r0, r1, ell, nu = s.symbols('q0 q1 q2 r0 r1 ell nu')
    t0, t1, w0, w1 = s.symbols('t0 t1 w0 w1')
    beta = s.symbols('beta0:4')
    Q, R, L = q0+q1*c+q2*c*c, r0+r1*c, ell+q2*c
    T, W = t0+t1*c, w0+w1*c
    B = sum(beta[i]*c**i for i in range(4))
    D = base.E(2, 0)
    C = projective(p0=q0, p1=q1, p2=nu, p3=q2,
                   q0=r0, q1=r1, q2=ell)
    P = projective(p0=t0, p1=t1, q0=w0, q1=w1)
    linear_completeness(D, C, (q0, q1, q2, r0, r1, ell, nu),
                        P, (t0, t1, w0, w1), B, beta)
    H = comm(D, C)
    base.zero(field(C)-s.Matrix([Q+nu*d, R+L*d]))
    base.zero(field(H)-s.Matrix([-nu, -L]))
    E = s.expand(Q*s.diff(B, c)-(s.diff(Q, c)+L)*B-Q*L+nu*R)
    F = s.expand(T*s.diff(B, c)-s.diff(T, c)*B+nu*W-(1+L)*T)
    actual = [lie(field(H), B), lie(field(C), B)+wedge(field(C), field(H)),
              lie(field(P), B)+wedge(field(D-H), field(P))]
    base.zero([actual[0]+nu*s.diff(B, c), actual[1]-E-nu*d*s.diff(B, c),
               actual[2]-F])
    pi = regular.pi_matrix(a*D, C+b*H+a*P, B)
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    base.zero([pf-a*(B+Q+nu*(d-b)+a*T)])
    # The nu != 0 locus: all pure coefficients and the cubic leading term of E.
    assert s.Poly(E, c).coeff_monomial(c**3).subs(dict(zip(beta, (beta[0], 0, 0, 0)))) == -q2*q2
    rule = {q2: 0, beta[1]: 0, beta[2]: 0, beta[3]: 0,
            r0: (beta[0]*(q1+ell)+ell*q0)/nu, r1: ell*q1/nu,
            w0: (beta[0]*t1+(1+ell)*t0)/nu, w1: (1+ell)*t1/nu}
    base.zero([s.cancel(e.subs(rule, simultaneous=True)) for e in (E, F)])
    # The Q=L=T=nu=0 locus is exactly a subfamily of N_y^dl.
    collinear = pi.subs({q0: 0, q1: 0, q2: 0, ell: 0, nu: 0, t0: 0, t1: 0})
    base.zero(base.jacobi(collinear))
    globality(collinear, (r0, r1, w0, w1)+beta)
    # On nu=0, the C equation is the binary-cubic stabilizer equation for B+Q.
    fp = s.expand(B+Q)
    base.zero([E.subs(nu, 0)-(Q*s.diff(fp, c)-(s.diff(Q, c)+L)*fp)])
    # If this binary cubic is reduced, its degree is 2 or 3 and T must vanish.
    for degree in (2, 3):
        leading = s.symbols('leading', nonzero=True)
        g = sum(beta[i]*c**i for i in range(degree))+leading*c**degree
        obstruction = s.expand(T*s.diff(g, c)-t1*g-T)
        assert s.Poly(obstruction, c).coeff_monomial(c**degree) == (degree-1)*leading*t1
        assert s.Poly(obstruction.subs(t1, 0), c).coeff_monomial(c**(degree-1)) == degree*leading*t0
    print('Minimal nilpotent: full 7+4+4-parameter slice and three polynomial identities: PASS', flush=True)
    print('Minimal nilpotent: Pfaffian, nu!=0 closed-point formulas, N_y^dl locus, reduced-cubic implication: PASS', flush=True)


def globality(pi, parameters):
    """Every parameter coefficient is a vector in the fixed 84-dimensional space."""
    polys = {ij: s.Poly(s.expand(pi[ij]), *parameters) for ij in engine.PAIRS}
    monomials = set().union(*(set(poly.monoms()) for poly in polys.values()))
    for monomial in monomials:
        coefficient = six([polys[ij].coeff_monomial(monomial)
                           for ij in engine.PAIRS])
        engine.coordinates(regular.dictionary(coefficient))


def main():
    general_identity()
    mixed_jordan()
    regular_nilpotent()
    minimal_nilpotent()
    print('All certified identities are exact over QQ; remaining minimal-type membership is not asserted.')


if __name__ == '__main__':
    main()
