"""Pure-mixed rank six with one maximal-parabolic support.

2026-12-08 / v0.45.  Retains all 48 target coefficients before normalization.
Checks the exact Jacobi reduction, both frame types, all four-dimensional
linear kernels, their complete rank-drop ideals, and the Poisson pencil
joining the point-stabilizer family to the known monopole component.
The manuscript supplies the exhaustive frame normalization and the
irreducible kernel-bundle/unique-component argument.
"""
from argparse import ArgumentParser
from itertools import combinations

import sympy as s

import check_product as cp
from check_product_puremixed_large_support import rank


a, b, c, d = s.symbols('a b c d')
COORDS = (a, b, c, d)
z = s.symbols('z0:4')
RADIAL = s.Matrix([c, d])
FIELDS = [s.Matrix([c, 0]), s.Matrix([0, d]), s.Matrix([1, 0]),
          s.Matrix([0, 1]), s.Matrix([d, 0]), s.Matrix([0, c]),
          c*RADIAL, d*RADIAL]


def zero(expressions):
    assert all(s.expand(value) == 0 for value in expressions)


def bracket(x, y):
    return (y.jacobian((c, d))*x-x.jacobian((c, d))*y).applyfunc(s.expand)


def wedge(x, y):
    return s.expand(s.det(s.Matrix.hstack(x, y)))


def coefficients(expressions):
    return [value for expression in expressions
            for value in s.Poly(s.expand(expression), c, d).coeffs()]


def field_coordinates(field):
    first, second = [s.Poly(s.expand(value), c, d) for value in field]
    result = s.Matrix([first.coeff_monomial(c), second.coeff_monomial(d),
                       first.coeff_monomial(1), second.coeff_monomial(1),
                       first.coeff_monomial(d), second.coeff_monomial(c),
                       first.coeff_monomial(c*c), second.coeff_monomial(d*d)])
    zero(field-sum((co*x for co, x in zip(result, FIELDS)), s.zeros(2, 1)))
    return result


def tensor(kind, levi, p, q):
    y0, y1, g, h = levi
    if kind == 'line':
        u = p+a*y0+b*g
        v = q+a*h+b*y1
    else:
        assert kind == 'point'
        u = a*y0+b*g+a*a*p+a*b*q
        v = a*h+b*y1+a*b*p+b*b*q
    result = s.zeros(4)
    result[:2, 2:] = s.Matrix.hstack(u, v).T
    result[2:, :2] = -result[:2, 2:].T
    return result.applyfunc(s.expand)


def jacobi(bivector):
    return [s.expand(sum(
        bivector[i, ell]*s.diff(bivector[j, k], COORDS[ell])
        + bivector[j, ell]*s.diff(bivector[k, i], COORDS[ell])
        + bivector[k, ell]*s.diff(bivector[i, j], COORDS[ell])
        for ell in range(4)))
        for i, j, k in combinations(range(4), 3)]


def dictionary(bivector, rule=None):
    if rule:
        bivector = bivector.subs(rule)
    return {(i, j): {mon: value for mon, value in
                     s.Poly(bivector[i, j], *COORDS).terms() if value}
            for i, j in combinations(range(4), 2) if bivector[i, j] != 0}


def levi(branch):
    if branch == 'ss':
        return (s.Matrix([2*c, 0]), s.Matrix([0, -2*d]),
                c*RADIAL, d*RADIAL)
    assert branch == 'nil'
    return (s.Matrix([0, -c]), d*RADIAL-s.Matrix([0, c]),
            c*RADIAL, -RADIAL)


def family(kind, branch):
    z0, z1, z2, z3 = z
    if (kind, branch) == ('line', 'ss'):
        p = -z0*c*RADIAL/2+z1*d*RADIAL/2+s.Matrix([
            2*z3*c+2*z1, -2*z2*c])
        q = z2*c*RADIAL+z3*d*RADIAL+s.Matrix([
            z1*d, z0*d+4*z2])
    elif (kind, branch) == ('line', 'nil'):
        p = z3*c*RADIAL+s.Matrix([-z2*c+z1*d, z0*c+z1])
        q = z3*(d*RADIAL-s.Matrix([0, c]))+z0*RADIAL+s.Matrix([z1, z2])
    elif (kind, branch) == ('point', 'ss'):
        p = -z1*c*RADIAL/2-z0*d*RADIAL/2+s.Matrix([2*z2*c+2*z3*d, 0])
        q = z2*c*RADIAL+z3*d*RADIAL+s.Matrix([0, z1*c+z0*d])
    else:
        assert (kind, branch) == ('point', 'nil')
        p = s.Matrix([z1*c+z0*d, -z2*c-z3*d])
        q = z2*c*RADIAL+z3*d*RADIAL+s.Matrix([0, z1*c+z0*d])
    return levi(branch), p, q


def remaining_conditions(kind, data, p, q):
    y0, y1, g, h = data
    if kind == 'line':
        return (list(bracket(y0, q)+bracket(p, h))
                + list(bracket(g, q)+bracket(p, y1))
                + [wedge(p, y0)+wedge(q, g), wedge(p, h)+wedge(q, y1)])
    f = y0-y1
    return (list(bracket(p, h))+list(bracket(g, q))
            + list(bracket(f, p)+bracket(q, h))
            + list(bracket(f, q)+bracket(g, p))
            + [wedge(y0, p)+wedge(h, q), wedge(g, p)+wedge(y1, q)])


def full_48_reduction():
    variables = s.symbols('r0:48')
    fields = [sum((variables[8*i+j]*FIELDS[j] for j in range(8)), s.zeros(2, 1))
              for i in range(6)]
    y0, y1, g, h, p, q = fields
    f = y0-y1
    l20 = bracket(y0, h)
    l11 = bracket(y0, y1)+bracket(g, h)
    l02 = bracket(g, y1)
    for kind in ('line', 'point'):
        if kind == 'line':
            target = (bracket(p, q)+a*(bracket(y0, q)+bracket(p, h))
                      + b*(bracket(g, q)+bracket(p, y1))
                      + a*a*l20+a*b*l11+b*b*l02)
            wa = wedge(p, y0)+wedge(q, g)-a*wedge(g, h)-b*wedge(f, g)
            wb = wedge(p, h)+wedge(q, y1)+a*wedge(f, h)+b*wedge(g, h)
        else:
            target = (a*a*l20+a*b*l11+b*b*l02+a**3*bracket(p, h)
                      + b**3*bracket(g, q)
                      + a*a*b*(bracket(f, p)+bracket(q, h))
                      + a*b*b*(bracket(f, q)+bracket(g, p)))
            first = wedge(y0, p)+wedge(h, q)
            second = wedge(g, p)+wedge(y1, q)
            wa = -a*wedge(g, h)-b*wedge(f, g)+a*a*first+a*b*second
            wb = a*wedge(f, h)+b*wedge(g, h)+a*b*first+b*b*second
        actual = jacobi(tensor(kind, (y0, y1, g, h), p, q))
        zero(s.Matrix(actual)-s.Matrix([target[0], target[1], wa, wb]))
        print(kind, ': all 48 target coefficients, exact full Jacobi reduction: PASS')


def frame_operator():
    entries = s.symbols('f0:3 g0:3 h0:3')
    C = s.Matrix(3, 3, entries)
    f0, g0, h0 = C[:, 0]
    action = s.Matrix([[0, -2*h0, 2*g0], [-g0, f0, 0], [h0, 0, -f0]])
    numerator = C.adjugate()*action*C
    zero(action*C[:, 0])
    zero(numerator[:, 0])
    zero([s.trace(numerator)])
    zero(C*numerator-C.det()*action*C)
    print('General GL3 frame: regular operator after det(C) inversion, '
          'zero evaluation and trace, exact conjugation identity: PASS')


def normal_kernels():
    variables = s.symbols('p0:8 q0:8')
    pfree = sum((co*x for co, x in zip(variables[:8], FIELDS)), s.zeros(2, 1))
    qfree = sum((co*x for co, x in zip(variables[8:], FIELDS)), s.zeros(2, 1))
    for kind in ('line', 'point'):
        for branch in ('ss', 'nil'):
            data, p, q = family(kind, branch)
            equations = coefficients(remaining_conditions(kind, data, pfree, qfree))
            matrix, rhs = s.linear_eq_to_matrix(equations, variables)
            assert rhs == s.zeros(matrix.rows, 1) and rank(matrix) == 12
            kernel = field_coordinates(p).col_join(field_coordinates(q)).jacobian(z)
            assert rank(kernel) == 4 and matrix*kernel == s.zeros(matrix.rows, 4)
            if kind == 'line':
                zero(bracket(p, q))
            zero(jacobi(tensor(kind, data, p, q)))
            initial = s.Matrix.hstack(*(field_coordinates(x) for x in data))
            assert rank(initial) == 4
            quotient = s.Matrix.hstack(*initial.T.nullspace()).T
            projection = quotient*s.Matrix.hstack(field_coordinates(p), field_coordinates(q))
            minors = [s.expand(projection[i, 0]*projection[j, 1]
                               - projection[i, 1]*projection[j, 0])
                      for i, j in combinations(range(projection.rows), 2)]
            if kind == 'line':
                expected = [z[1]**2, z[1]*z[2], z[2]**2]
            elif branch == 'ss':
                expected = [z[1]*z[3]]
            else:
                expected = [z[0]**2]
            assert list(s.groebner(minors, *z)) == list(s.groebner(expected, *z))
            if kind == 'point':
                rank_four = [z[1], z[3]] if branch == 'ss' else [z[0], z[1]+z[3]]
                assert list(s.groebner(list(projection), *z)) == list(s.groebner(rank_four, *z))
                assert p.subs({c: 0, d: 0}) == q.subs({c: 0, d: 0}) == s.zeros(2, 1)
            print(kind, branch, ': exact linear rank 12/kernel 4, universal Jacobi, '
                  'full rank-drop ideal', list(s.groebner(expected, *z)), ': PASS')


def monopole_bridge(show=False):
    monopole = cp.monopole_family()
    data, p, q = family('line', 'nil')
    initial = dictionary(tensor('line', data, p, q), dict(zip(z, (0, 1, 0, 0))))
    assert cp.coordinates(initial) == cp.coordinates(monopole[0])

    data, p, q = family('point', 'nil')
    point = dictionary(tensor('point', data, p, q), dict(zip(z, (1, 0, 0, 0))))
    delta = cp.sum_objects([
        (1, cp.wedge(cp.VX[2], cp.vector_sum([(1, cp.VY[3]), (1, cp.VY[4])]))),
        (1, cp.wedge(cp.VX[3], cp.VY[2])),
        (1, cp.wedge(cp.VX[4], cp.VY[2]))])
    assert not cp.jacobi(point) and not cp.jacobi(delta)
    assert not cp.jacobi_derivative(point, delta)
    endpoint = cp.sum_objects([(1, point), (1, delta)])
    assert cp.coordinates(endpoint) == cp.coordinates(cp.sum_objects([
        (1, monopole[0]), (1, monopole[2])]))

    J = s.Matrix(cp.derivative_matrix(endpoint))
    D = s.Matrix(cp.parameter_matrix(endpoint, monopole))
    assert J*D == s.zeros(160, D.cols)
    for name, matrix, expected, minor in [('endpoint J', J, 65, 73),
                                          ('endpoint D', D, 19, 95)]:
        certificate = cp.rank_certificate(matrix.tolist())
        assert rank(matrix) == expected and certificate[0] == expected
        assert certificate[3] == minor
        if show:
            print(name, certificate)
    Jpoint = s.Matrix(cp.derivative_matrix(point))
    certificate = cp.rank_certificate(Jpoint.tolist())
    assert rank(Jpoint) == 65 and certificate[0] == 65 and certificate[3] == 98
    assert rank(Jpoint[:, 10:74]) == 45
    if show:
        print('point J', certificate)
    mixed = s.Matrix(8, 8, cp.coordinates(point)[10:74])
    assert rank(mixed) == 6
    assert mixed[2:4, :] == s.zeros(2, 8) and mixed[:, 2:4] == s.zeros(8, 2)
    print('Line normal point = monopole initial point; point-normal pencil '
          'endpoint = Mstar+M1, universal Poisson, QQ65/19, JD=0, '
          'minors73/95, point J65/minor98, both point supports: PASS')


def main(show=False):
    full_48_reduction()
    frame_operator()
    normal_kernels()
    monopole_bridge(show)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
