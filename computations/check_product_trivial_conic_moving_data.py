"""Exhaust the k=3 zero-exponent frames with a nonconstant linear conic.

2026-12-07 / v0.31. Exact rational arithmetic, full 64 mixed coefficients,
all flatness and Jacobi equations, and memberships in V_x and J.
The separate linear-line checker handles the degree-two conic with rows (1,3,3).
"""
import itertools
import sympy as s
import check_product as global_model
import check_product_order_two_pencil_tangent as base
import check_product_semisimple_open as semisimple
import check_product_semisimple_zero as zero_slice
import check_product_trivial_conic_zero_frames as frames

a, b, c, d = base.coords
f = a*b-1
base.f = f
xs, bs = base.xs, base.bs
y0, y1, y2 = s.symbols('y0 y1 y2')
Y = s.Matrix([y0, y1, y2])
affine_Y = s.Matrix([1, c, d])
half = s.Rational(1, 2)


def metric(u, v):
    return s.Matrix([[0, 0, 1], [0, 1, u], [1, u, v]])


def equations_for_metric(Q):
    return base.coeffs(list(base.V.T*Q+Q*base.V-f*Q.diff(a))
                       + list(base.U.T*Q+Q*base.U+f*Q.diff(b)))


def same_ideal(left, right, variables):
    assert list(base.gb(left, variables)) == list(base.gb(right, variables))


def pure_equations(B):
    return [bs[j]-s.Poly(B, c, d).coeff_monomial(base.monomials[j])
            for j in range(10)]


def phi(U, V, B):
    return s.expand(f*B-s.det(s.Matrix.hstack(affine_Y, U*affine_Y, V*affine_Y)))


def normalizer_checks():
    u, v, t, z = s.symbols('u v t z', nonzero=True)
    J = metric(0, 0)
    G = s.Matrix([[1, t, -t*t/2], [0, 1, -t], [0, 0, 1]])
    base.zero(G.T*J*G-J)
    base.zero(G.T*metric(u, v)*G-metric(u, v-2*t*u))
    D = s.diag(z, 1, 1/z)
    base.zero(D.T*metric(u, v)*D-metric(u/z, v/z**2))
    # These constant congruences remove the v-component parallel to u and
    # normalize nonzero coefficients; source scaling preserves ab-1.
    print('Constant congruence normalizers of the complete symmetric pencil: PASS')


def parameter_pencil_exclusion():
    nu = s.symbols('nu')
    equations = equations_for_metric(metric(a+b, nu*(a-b)))
    independent = [e for e in equations if not e.has(nu)]
    sol = next(iter(s.linsolve(independent, xs)))
    free = sorted(set().union(*(z.free_symbols for z in sol)), key=str)
    rule = dict(zip(xs, sol))
    remaining = [s.expand(e.subs(rule, simultaneous=True)) for e in equations]
    G = base.gb(remaining, free+[nu])
    assert G.reduce(nu)[1] == 0
    print('u=a+b, v=nu(a-b): full global metric equations force nu=0: PASS')


def flat_expected(name):
    m = xs
    if name == 'N2_a':
        return [m[14]+m[6], m[17], m[21], m[22], m[30], m[38], m[44],
                m[46], m[47], m[52], m[54], m[55]+s.Rational(1, 4), m[62]]
    if name == 'N2_ab':
        return [m[14]+m[6], m[22], m[30], m[36], m[38], m[39], m[44],
                m[46], m[47], m[54], m[60], m[62], m[63]-s.Rational(1, 4)]
    if name == 'N_a':
        return [m[17]+2*m[55], m[21]+m[47]+2*m[54]+1, m[22]+m[55]**2/2,
                m[41], m[46], m[47]**2+2*m[47], m[47]*m[54],
                (m[47]+2)*m[55], m[49], m[54]**2+m[54]/2, m[54]*m[55]]
    if name == 'N_a_b':
        return [m[22]+m[55]**2/2, m[36]+half, m[39]+m[55], m[41],
                m[46], m[47]+2, m[60], m[63]-1]
    assert name == 'N_ab'
    return [m[33], m[38], m[39], m[41], m[46], m[47], m[57], m[62]-half, m[63]]


def flat_rules(name, free):
    # The following substitutions are the complete closed-point branches
    # of flat_expected, with no inversion of a parameter.
    m = xs
    z = {x: s.Integer(0) for x in free}
    if name == 'N2_a':
        z.update({m[6]: m[6], m[14]: -m[6], m[55]: -s.Rational(1, 4)})
        return [('log', z)]
    if name == 'N2_ab':
        z.update({m[6]: m[6], m[14]: -m[6], m[63]: s.Rational(1, 4)})
        return [('empty', z)]
    if name == 'N_a':
        out = []
        for label, h, k, t in [('J', -2, 0, m[55]), ('V', 0, 0, 0),
                                ('log', 0, -half, 0)]:
            r = dict(z)
            r.update({m[17]: -2*t, m[21]: -h-2*k-1, m[22]: -t*t/2,
                      m[47]: s.sympify(h), m[54]: s.sympify(k), m[55]: s.sympify(t)})
            out.append((label, r))
        return out
    if name == 'N_a_b':
        z.update({m[22]: -m[55]**2/2, m[36]: -half, m[39]: -m[55],
                  m[47]: -2, m[55]: m[55], m[63]: 1})
        return [('J', z)]
    z[m[62]] = half
    return [('empty', z)]


def exhaust_linear_metrics():
    cases = [('N2_a', 0, a, 14), ('N2_ab', 0, a+b, 14),
             ('N_a', a, 0, 9), ('N_a_b', a, b, 9), ('N_ab', a+b, 0, 9)]
    for name, qu, qv, dimension in cases:
        Q = metric(qu, qv)
        solution = next(iter(s.linsolve(equations_for_metric(Q), xs)))
        free = sorted(set().union(*(z.free_symbols for z in solution)), key=str)
        assert len(free) == dimension
        rule = dict(zip(xs, solution))
        U = base.U.subs(rule, simultaneous=True).applyfunc(s.expand)
        V = base.V.subs(rule, simultaneous=True).applyfunc(s.expand)
        flat = base.coeffs(f*(U.diff(a)+V.diff(b))-b*U-a*V+V*U-U*V)
        same_ideal(flat, flat_expected(name), free)
        for label, sub in flat_rules(name, free):
            u = U.subs(sub, simultaneous=True).applyfunc(s.expand)
            v = V.subs(sub, simultaneous=True).applyfunc(s.expand)
            remaining = sorted((set().union(*(z.free_symbols for z in list(u)+list(v)))
                                - {a, b}), key=str)
            all_jacobi = base.coeffs(base.jacobi(base.bivector(u, v)), base.coords)
            if label == 'empty':
                assert list(base.gb(all_jacobi, list(bs)+remaining)) == [1]
                continue
            if name == 'N2_a':
                t, g = xs[6], bs[9]
                B = (g*c**3+(12*g-1)*t*c*c*d+6*(8*g-1)*t*t*c*d*d
                     +8*(8*g-1)*t**3*d**3+c*d/4+t*d*d)
                wanted = pure_equations(B)
            elif label == 'log':
                B = bs[9]*c**3+c*d/2
                wanted = pure_equations(B)
            elif label == 'V':
                B = c*d
                wanted = pure_equations(B)
            else:
                B = -c*d+(d**3 if name == 'N_a_b' else 0)
                wanted = pure_equations(B)+[xs[55]]
            same_ideal(all_jacobi, wanted, list(bs)+remaining)
            if label == 'log':
                assert s.rem(phi(u, v, B), f, a, b, c, d) == 0
            elif label == 'J':
                u, v = u.subs(xs[55], 0), v.subs(xs[55], 0)
                la = s.Integer(name == 'N_a_b')
                expected_u, expected_v, expected_b = lambda_data(la)
                base.zero(u-expected_u); base.zero(v-expected_v)
                assert B == expected_b
            else:
                expected_u, expected_v, expected_b = V_data()
                base.zero(u-expected_u); base.zero(v-expected_v)
                assert B == expected_b
        print(name+': full 64-coefficient solution, exact flatness ideal and every Jacobi branch: PASS')


def V_data():
    return (s.Matrix([[0, 0, 0], [1, a, 0], [0, -1, -a]]),
            s.Matrix([[-b, -1, 0], [0, 0, 0], [0, 0, b]]), c*d)


def lambda_data(la):
    return (s.Matrix([[0, -la*b/2, -la*a*b+la/2], [-1, -a, -la*b/2], [0, 1, a]]),
            s.Matrix([[-b, 1, 2*a-la*b*b], [0, 0, -2], [0, 0, b]]), la*d**3-c*d)


def object_matrix(point):
    out = s.zeros(4)
    for (i, j), poly in point.items():
        out[i, j] = semisimple.affine_expr(poly)
        out[j, i] = -out[i, j]
    return out


def normal_forms_and_memberships():
    U, V, B = V_data()
    pi = base.bivector(U, V, B)
    base.zero(base.jacobi(pi))
    Q = metric(a, 0)
    R = s.Matrix([[b, 1, 0], [1, a, 0], [b*b, -a*b*b+2*b, -2*f*f]])
    assert s.expand(R.det()+2*f**3) == 0
    z = R*Y
    assert s.expand(z[0]**2-z[1]*z[2]-f*f*(Y.T*Q*Y)[0]) == 0
    assert s.factor(phi(U, V, B)+(b+c)*(affine_Y.T*Q*affine_Y)[0]) == 0
    for var, M, sign in [(a, V, 1), (b, U, -1)]:
        base.zero(f*R.diff(var)-s.diff(f, var)*R-sign*R*M)
    identified = frames.push(pi, (a, b, -1/c, d/c), (a, b, -1/c, -d/c))
    base.zero(identified-object_matrix(zero_slice.point(zero_slice.one_values(-1, -2, -1, 1, 0))))
    print('(1,1,4): primitive tangent frame and exact V_x slice identification: PASS')

    la = s.symbols('lambda')
    U, V, B = lambda_data(la)
    pi = base.bivector(U, V, B)
    base.zero(base.jacobi(pi))
    Q = metric(a, la*b)
    ell = s.Matrix([[b, -1, -2*a+la*b*b/2]])
    R = s.Matrix([list(ell), [1, -a, -2*a*a+la*b/2],
                  [b*b, a*b*b-2*b, la*b**3/2-2]])
    assert s.expand(R.det()-2*f**3) == 0
    base.zero(ell*Q.adjugate()*ell.T+s.Matrix([[f*f]]))
    assert s.expand(phi(U, V, B)-(ell*affine_Y)[0]*(affine_Y.T*Q*affine_Y)[0]) == 0
    for var, M, sign in [(a, V, 1), (b, U, -1)]:
        base.zero(f*R.diff(var)-s.diff(f, var)*R-sign*R*M)
    z = R*Y
    assert s.expand(z[0]**2-z[1]*z[2]-f*f*(Y.T*Q*Y)[0]) == 0
    identified = frames.push(pi.subs(la, 0), (a, b, 1/c, 2*d/c), (a, b, 1/c, d/(2*c)))
    base.zero(identified-object_matrix(semisimple.family(3, s.Integer(1))))
    print('(1,2,3)/(2,2,3): universal lambda family, frames, and exact J point at lambda=0: PASS')

    # A single smooth point of J proves membership of the whole irreducible
    # actual Poisson family, including the nonzero lambda orbit.
    integer_pi = (2*pi.subs(la, 0)).applyfunc(s.expand)
    point = {ij: {ex: int(co) for ex, co in s.Poly(integer_pi[ij], *base.coords).terms() if co}
             for ij in global_model.PAIRS if integer_pi[ij] != 0}
    global_model.coordinates(point)
    assert not global_model.jacobi(point)
    certificate = global_model.rank_certificate(global_model.derivative_matrix(point))
    assert certificate[0] == 65 and certificate[3] == 62
    print('lambda=0 in J: full Jacobi 65-minor = 62 mod 101; unique smooth component: PASS')


def main():
    normalizer_checks()
    parameter_pencil_exclusion()
    exhaust_linear_metrics()
    normal_forms_and_memberships()
    print('Every k=3 zero-exponent input with e=1 is in V_x or J; the linear-line checker handles e=2.')


if __name__ == '__main__':
    main()
