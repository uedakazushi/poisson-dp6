"""Tangent source and smooth conic plus tangent horizontal residual.

2026-12-07 / v0.33. Exact local valuation identities, the bounded finite
input, scalar horizontal equations, and the complete constant-metric
branch. This checker does not classify every nonconstant-metric profile.
Two exact degree-one metric examples are also checked. The first is an
explicit V_x boundary; the second is a single G orbit in J for every h.
Use --tangent-spaces for their exact tangent-space and orbit observations.
"""
import itertools
import sympy as s

a, b, c, d = s.symbols('a b c d')
coords = (a, b, c, d)
f = b-a*a
y = s.symbols('y0:3')
Y = s.Matrix(y)


def zero(values):
    assert all(s.cancel(value) == 0 for value in values)


def valuations_and_degrees():
    t = s.symbols('t', positive=True)
    p, q = s.symbols('p q', integer=True, positive=True)
    Q = s.Matrix([[0, 0, 1], [0, -1, 0], [1, 0, 0]])
    diagonal = s.diag(1, t**p, t**q)
    changes = {
        'conic': s.Matrix.hstack(s.eye(3)[:, 2], s.eye(3)[:, 1], s.eye(3)[:, 0]),
        'line': s.Matrix.hstack(s.eye(3)[:, 1], s.eye(3)[:, 0], s.eye(3)[:, 2]),
        'contact': s.Matrix.hstack(s.eye(3)[:, 0], s.eye(3)[:, 2], s.eye(3)[:, 1]),
    }
    pulled = {}
    for name, G in changes.items():
        N = G*diagonal
        M = N.T*Q*N
        assert s.simplify(M.det()/t**(2*(p+q))) == Q.det()*G.det()**2
        pulled[name] = s.expand((Y.T*M*Y)[0])
    assert s.simplify(pulled['conic']-(2*t**q*y[0]*y[2]-t**(2*p)*y[1]**2)) == 0
    assert s.simplify(pulled['line']-(2*t**(p+q)*y[1]*y[2]-y[0]**2)) == 0
    assert s.simplify(pulled['contact']-(2*t**p*y[0]*y[1]-t**(2*q)*y[2]**2)) == 0
    assert 2*(1+1)-3*1 == 1
    assert 2*(1+2)-3*2 == 0
    assert s.expand(2*(1+q)) == 2+2*q
    assert s.expand(2*(p+p+1)-3*p) == p+2
    assert [j for j in range(1, 5) if 2+2*j <= 4] == [1]
    assert [j for j in range(1, 5) if j+2 <= 4] == [1, 2]

    profiles = [(u, e, dd) for u in (0, 1, 3, 4) for e in range(4)
                for dd in range(4-e) if 2*u <= 3*e]
    assert len(profiles) == 20
    remaining = [profile for profile in profiles if profile[1] != 0]
    assert len(remaining) == 16
    assert remaining == (
        [(u, e, dd) for u in (0, 1) for e in (1, 2, 3) for dd in range(4-e)]
        + [(3, 2, 0), (3, 2, 1), (3, 3, 0), (4, 3, 0)])
    print('All local quadratic valuations and exactly sixteen remaining necessary degree profiles: PASS')


def horizontal_scalar_identities():
    values = s.symbols('q0:6')
    Q = s.Matrix([[values[0], values[1], values[2]],
                  [values[1], values[3], values[4]],
                  [values[2], values[4], values[5]]])
    z = s.symbols('m0:8')
    O = s.Matrix([[z[0], z[1], z[2]], [z[3], z[4], z[5]],
                  [z[6], z[7], -z[0]-z[4]]])
    ell = s.Matrix([s.symbols('ell0:3')])
    u, h = s.symbols('u h')
    r = u/3-1
    dQ = O.T*Q+Q*O+u*h*Q/3
    dell = ell*O-r*h*ell
    zero([s.trace(Q.adjugate()*dQ)-u*h*Q.det()])
    cubic = (ell*Y)[0]*(Y.T*Q*Y)[0]
    derivative = (dell*Y)[0]*(Y.T*Q*Y)[0]+(ell*Y)[0]*(Y.T*dQ*Y)[0]
    covariant = sum((O*Y)[i]*s.diff(cubic, y[i]) for i in range(3))
    zero([covariant-derivative+h*cubic])
    print('Trace fixes u/3 and the line scalar r=u/3-1; ell*q/f is horizontal: PASS')


def bivector(pure, U, V, B):
    pi = s.zeros(4)
    for (i, j), value in zip(itertools.combinations(range(4), 2), (pure, *U, *V, B)):
        pi[i, j], pi[j, i] = value, -value
    return pi


def jacobi(pi):
    return [s.expand(sum(pi[i, r]*s.diff(pi[j, k], coords[r])
                         + pi[j, r]*s.diff(pi[k, i], coords[r])
                         + pi[k, r]*s.diff(pi[i, j], coords[r])
                         for r in range(4)))
            for i, j, k in itertools.combinations(range(4), 3)]


def bracket(X, Z, variables):
    return Z.jacobian(variables)*X-X.jacobian(variables)*Z


def lie_pure(X, B, variables):
    return sum(X[i]*s.diff(B, variable) for i, variable in enumerate(variables)) - B*sum(
        s.diff(X[i], variable) for i, variable in enumerate(variables))


def zero_pure_and_deformation():
    x = s.symbols('x0:8')
    lam = s.symbols('lambda')
    E = s.Matrix([1, 2*a])
    Ysource = s.Matrix([a*x[0]+x[2]+b*x[4]+a*a*x[6]+a*b*x[7],
                       b*x[1]+x[3]+a*x[5]+a*b*x[6]+b*b*x[7]])
    equations = list(bracket(E, Ysource, (a, b)))
    equations.append(s.det(s.Matrix.hstack(E, Ysource))-lam)
    coefficients = [co for value in equations for co in s.Poly(value, a, b).coeffs()]
    wanted = (0, 0, x[5]/2, lam, 0, x[5], 0, 0)
    assert s.linsolve(coefficients, x) == s.FiniteSet(wanted)

    t = s.symbols('t')
    X = s.Matrix([1+t*a, 2*a+2*t*b])
    F = s.Matrix([0, 1])
    Z = s.Matrix([-c, -2*d])
    W = s.Matrix([1, c])
    q = 2*d-c*c
    A = (1+t*a)*f
    B = 2*t*c*q
    zero(bracket(X, F, (a, b))+2*t*F)
    zero(bracket(Z, W, (c, d))-W)
    zero([s.det(s.Matrix.hstack(Z, W))-q])
    zero([lie_pure(X, A, (a, b)),
          lie_pure(F, A, (a, b))-s.det(s.Matrix.hstack(X, F)),
          lie_pure(Z, B, (c, d)), lie_pure(W, B, (c, d))-2*t*q])
    pi = bivector(A, X[0]*Z, X[1]*Z+W, B)
    zero(jacobi(pi))
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    zero([pf-(1+t*a)*q*(2*t*c*f-1)])
    print('All zero-pure source fields and the actual universal Poisson deformation: PASS')

    normal = pi.subs(t, 0)
    N = s.Matrix([[1, 0, 0], [a, f, 0], [a*a/2, a*f, f*f]])
    assert s.expand(N.det()-f**3) == 0
    affine_y = s.Matrix([1, c, d])
    for variable, sign, target in ((b, -1, s.Matrix([normal[0, 2], normal[0, 3]])),
                                    (a, 1, s.Matrix([normal[1, 2], normal[1, 3]]))):
        M = sign*f*N.inv()*N.diff(variable)
        MY = M*affine_y
        zero([MY[1]-c*MY[0]-target[0], MY[2]-d*MY[0]-target[1]])
    horizontal = -y[0]*(2*y[0]*y[2]-y[1]*y[1])
    pulled = horizontal.subs(dict(zip(y, N*Y)), simultaneous=True)/N.det()
    zero([pulled-horizontal/f])
    # The first source row is non-logarithmic for every a along f=0.
    U = s.Matrix([normal[0, 2], normal[0, 3]])
    V = s.Matrix([normal[1, 2], normal[1, 3]])
    zero(V-2*a*U-W)
    assert any(value != 0 for value in W)
    # The target conic is invariant under both support fields.
    zero([Z[0]*s.diff(q, c)+Z[1]*s.diff(q, d)+2*q,
          W[0]*s.diff(q, c)+W[1]*s.diff(q, d)])
    print('Zero-pure normal frame, trivial projective monodromy, and conic-log deformation criterion: PASS')


def degree_one_metric_examples():
    h = s.symbols('h')
    J = s.Matrix([[0, 0, 1], [0, 1, 0], [1, 0, 0]])
    K = s.Matrix([[0, 0, 0], [1, 0, 0], [0, -1, 0]])
    U1 = s.Matrix([[1, a, 0], [0, 0, 0], [0, 0, -1]])
    V1 = s.Matrix([[a, b, 0], [1, a, 0], [0, -1, -2*a]])
    T1 = s.Matrix([[1, a, 0], [0, 1, 0], [0, 0, 1]])
    U2 = s.Matrix([[1, -a-h, -4*a*a-a*h-2*b],
                   [0, 0, 2*a+h], [0, 0, -1]])
    V2 = s.Matrix([[a-h, -a*h+b+h*h/2, -4*a*b+a*h*h/2+4*b*h],
                   [-1, -a, 4*b-h*h/2], [0, 1, h]])
    T2 = s.Matrix([[1, -a-h, -2*a*a-2*a*h-2*b-h*h/2],
                   [0, 1, 2*a+h], [0, 0, 1]])
    examples = [(U1, V1, -c*c*d, T1, 1, 0),
                (U2, V2, -d*(c*c+3*h*c*d+h*h*d*d-2*d), T2, -1, -4*b)]
    source = [(a, 0), (0, b), (1, 0), (0, 1),
              (b, 0), (0, a), (a*a, a*b), (a*b, b*b)]
    coefficients = s.symbols('v0:8')
    affine_y = s.Matrix([1, c, d])
    bivectors = []
    for U, V, B, T, epsilon, v in examples:
        assert s.trace(U) == s.trace(V) == 0
        for i, j in itertools.product(range(3), repeat=2):
            equations = [U[i, j]-sum(z*pair[0] for z, pair in zip(coefficients, source)),
                         V[i, j]-sum(z*pair[1] for z, pair in zip(coefficients, source))]
            equations = [co for value in equations for co in s.Poly(value, a, b).coeffs()]
            assert s.linsolve(equations, coefficients) != s.EmptySet
        Q = s.Matrix([[0, 0, 1], [0, 1, a], [1, a, v]])
        ell = T[0, :]
        zero(T.T*J*T-Q)
        assert Q.det() == -1
        zero(ell*Q.adjugate()*ell.T)
        UY, VY = U*affine_y, V*affine_y
        up = (UY[1]-c*UY[0], UY[2]-d*UY[0])
        vp = (VY[1]-c*VY[0], VY[2]-d*VY[0])
        pi = bivector(f, up, vp, B)
        bivectors.append(pi)
        zero(jacobi(pi))
        phi = -epsilon*(ell*affine_y)[0]*(affine_y.T*Q*affine_y)[0]
        zero([f*B-s.det(s.Matrix.hstack(affine_y, UY, VY))-phi])
        assert s.Poly(phi, a, b, c, d).total_degree() > 0
        assert any(s.expand(value.subs(b, a*a)) != 0 for value in V-2*a*U)
        R = (s.eye(3)+epsilon*a*K+a*a*K*K/2)*s.diag(1, f, f*f)*T
        zero([R.det()-f**3])
        zero(R*V-f*R.diff(a)+s.diff(f, a)*R)
        zero(R*U+f*R.diff(b)-s.diff(f, b)*R)
        zero(R.T*J*R-f*f*Q)
        F = -epsilon*y[0]*(2*y[0]*y[2]+y[1]*y[1])
        pulled = F.subs(dict(zip(y, R*Y)), simultaneous=True)
        zero([pulled+epsilon*f*f*(ell*Y)[0]*(Y.T*Q*Y)[0]])
    print('Two degree-one metric examples: globality, full Jacobi, tangent residual, rational frames: PASS')
    return h, bivectors


def first_degree_one_membership(examples):
    """A polynomial Poisson deformation and its exact identification with nu_2."""
    import check_product as engine

    t = s.symbols('t', nonzero=True)
    delta = bivector(b*b, (a, -3*b*d-1), (b, 0), d)
    family = examples[0]+t*t*delta
    zero(jacobi(delta))
    zero(jacobi(family))
    global_object = {
        ij: {exponent: co for exponent, co in s.Poly(s.expand(family[ij]), *coords).terms() if co}
        for ij in engine.PAIRS
    }
    engine.coordinates(global_object)

    forward = s.Matrix([1+2*t*(a+t*b), 1+2*t*(-a+t*b),
                        (c-t)/(c+t), -2*d/(t*(c+t))])
    inverse = {a: (a-b)/(4*t), b: (a+b-2)/(4*t*t),
               c: t*(1+c)/(1-c), d: -t*t*d/(1-c)}
    assert all(s.simplify(value) == 0 for value in
               forward.subs(inverse, simultaneous=True)-s.Matrix(coords))
    differential = forward.jacobian(coords)
    transformed = (differential*family*differential.T/(2*t)).subs(
        inverse, simultaneous=True).applyfunc(s.factor)
    nu2 = bivector(a*b-1, (-a*c+c*c, -2*a*d+c*d+2),
                   (-b*c+1, b*d+2*c), -c*d)
    zero(transformed-nu2)
    print('First degree-one example: universal global Poisson deformation and all six coefficients of nu_2 in V_x: PASS')


def second_degree_one_membership(h, examples):
    """The full h family is one orbit and deforms to a smooth-pure J point."""
    import check_product as engine

    def lift(field):
        pp, qq = (s.Poly(s.expand(value), c, d) for value in field)
        trace_zero = -(pp.coeff_monomial(c)+qq.coeff_monomial(d))/3
        return s.Matrix([
            [trace_zero, -pp.coeff_monomial(c*c), -pp.coeff_monomial(c*d)],
            [pp.coeff_monomial(1), trace_zero+pp.coeff_monomial(c), pp.coeff_monomial(d)],
            [qq.coeff_monomial(1), qq.coeff_monomial(c), trace_zero+qq.coeff_monomial(d)]])

    pi = examples[1]
    U = lift((pi[0, 2], pi[0, 3]))
    V = lift((pi[1, 2], pi[1, 3]))
    shift = s.symbols('shift')
    source = s.Matrix([[1, 0, 0], [shift, 1, 0], [shift*shift, 2*shift, 1]])
    target = s.Matrix([[1, -5*shift, -10*shift*shift], [0, 1, 4*shift], [0, 0, 1]])
    assert source.det() == target.det() == 1
    inverse_target = target.inv()
    inverse_source = {a: a-shift, b: b-2*shift*a+shift*shift}
    zero(target*U.subs(inverse_source, simultaneous=True)*inverse_target-U.subs(h, h-6*shift))
    zero(target*(V+2*shift*U).subs(inverse_source, simultaneous=True)*inverse_target-V.subs(h, h-6*shift))
    B_homogeneous = sum(co*y[0]**(3-i-j)*y[1]**i*y[2]**j
                        for (i, j), co in s.Poly(pi[2, 3], c, d).terms())
    zero([B_homogeneous.subs(dict(zip(y, inverse_target*Y)), simultaneous=True)
          -B_homogeneous.subs(h, h-6*shift),
          f.subs(inverse_source, simultaneous=True)-f])
    print('Second degree-one example: all h are G-equivalent by the exact shift h -> h-6s: PASS')

    t, inverse_t = s.symbols('t inverse_t')
    delta = bivector(2*a*b*b, (2*b*(a*c+2), -a*(a*c+2*b*d+2)),
                     (2*b*b*c, -b*(a*c+2*b*d+1)), c)
    family = pi.subs(h, 0)+t*delta
    zero(jacobi(delta))
    zero(jacobi(family))
    global_object = {
        ij: {exponent: co for exponent, co in s.Poly(s.expand(family[ij]), *coords).terms() if co}
        for ij in engine.PAIRS if family[ij] != 0
    }
    engine.coordinates(global_object)
    pf = family[0, 1]*family[2, 3]-family[0, 2]*family[1, 3]+family[0, 3]*family[1, 2]
    zero([pf.subs({a: 0, b: 0, c: 0, d: 1})-2,
          family[2, 3]+d*(c*c-2*d)-t*c])
    assert s.Poly(family[0, 2], *coords).coeff_monomial(a*a*c*d) == 4

    x0, x1, x2 = s.symbols('x0 x1 x2')
    cubic = x0*x0*x2-x0*x1*x1+2*t*x1*x2*x2
    zero([cubic.subs({x0: 1, x1: a, x2: b})-family[0, 1]])
    gradient = [s.diff(cubic, variable) for variable in (x0, x1, x2)]
    for chart in (x0, x1, x2):
        variables = [variable for variable in (x0, x1, x2) if variable != chart]+[t, inverse_t]
        equations = [equation.subs(chart, 1) for equation in gradient]+[t*inverse_t-1]
        assert list(s.groebner(equations, *variables)) == [1]
    print('Second degree-one example: global Poisson deformation, smooth first pure for all t != 0, and exclusion of S/P_net/H_x: PASS')


def tangent_space_observations(h, examples):
    """Exact ranks; component membership of both examples is checked separately."""
    import check_product as engine
    from sympy.polys.matrices import DomainMatrix

    def point(matrix):
        result = {}
        for ij in engine.PAIRS:
            terms = s.Poly(s.expand(matrix[ij]), *coords).terms()
            assert all(co.is_Integer for _, co in terms)
            if matrix[ij] != 0:
                result[ij] = {exponent: int(co) for exponent, co in terms if co}
        return result

    def certify(name, matrix):
        rational_rank = DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()
        modular_rank, rows, columns, minor = engine.rank_certificate(matrix)
        assert rational_rank == modular_rank
        assert engine.det_mod([[matrix[i][j] for j in columns] for i in rows]) == minor
        print(f'  {name}: exact QQ rank {rational_rank}; nonzero minor mod 101 = {minor}')
        return rational_rank

    for index, (pi, expected) in enumerate(zip(examples, ((67, 15, 4), (65, 16, 6))), 1):
        pp = point(pi.subs(h, 0))
        coefficients = engine.coordinates(pp)
        assert not engine.jacobi(pp)
        J = engine.derivative_matrix(pp)
        G = engine.parameter_matrix(pp, [])
        D = engine.parameter_matrix(pp, [pp])
        assert engine.annihilates(J, D)
        print(f'Degree-one metric example {index}, h=0:')
        assert certify('full Jacobi derivative', J) == expected[0]
        assert certify('G orbit', G) == expected[1]
        assert certify('G x scalar orbit', D) == expected[1]
        mixed_rank = DomainMatrix.from_Matrix(s.Matrix(8, 8, coefficients[10:74])).convert_to(s.QQ).rank()
        assert mixed_rank == expected[2]
        print(f'  tangent-space dimension {84-expected[0]}; exact mixed rank {mixed_rank}')
        if index == 2:
            Dh = engine.parameter_matrix(pp, [point(pi.diff(h).subs(h, 0))])
            assert engine.annihilates(J, Dh)
            assert certify('G orbit plus h derivative', Dh) == expected[1]
            print('  h derivative belongs to the G-orbit tangent space at h=0.')
    print('PASS: exact tangent/orbit observations; both examples have separately proved component membership.')


def main(tangent_spaces=False):
    valuations_and_degrees()
    horizontal_scalar_identities()
    zero_pure_and_deformation()
    h, examples = degree_one_metric_examples()
    first_degree_one_membership(examples)
    second_degree_one_membership(h, examples)
    if tangent_spaces:
        tangent_space_observations(h, examples)
    print('PASS: constant metrics and both explicit degree-one families are covered; sixteen-profile exhaustiveness is not asserted here.')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tangent-spaces', action='store_true',
                        help='check exact tangent-space and orbit ranks of the two examples')
    main(parser.parse_args().tangent_spaces)
