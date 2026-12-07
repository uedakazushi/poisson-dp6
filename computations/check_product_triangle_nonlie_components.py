"""Two triangle-pure 16-dimensional components with one non-Lie support.

2026-12-07 / v0.36. Universal Jacobi and Pfaffian identities, global84,
exact QQ ranks, actual family+G+scale tangent directions, mod101 minors.
The family and its factor exchange are certified; no exhaustion is claimed.
"""
from argparse import ArgumentParser

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as engine
import check_product_puremixed_rankthree as shared
import check_product_order_two_pencil_tangent as base

a, b, c, d = shared.COORDS
parameter = s.symbols('t')


def family():
    result = s.zeros(4)
    values = (a*b, 2*parameter*a*c+d-c*c, parameter*a*d-c*d,
              -b*c, -2*b*d, -parameter*c*d)
    for (i, j), value in zip(engine.PAIRS, values):
        result[i, j], result[j, i] = value, -value
    return result


def exact_rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def certificate(name, matrix, rank, minor, show):
    result = engine.rank_certificate(s.Matrix(matrix).tolist())
    assert result[0] == rank and result[3] == minor
    assert exact_rank(matrix) == rank
    print(f'{name}: QQ rank {rank}, nonzero minor {minor} mod101 PASS')
    if show:
        print('  rows:', result[1])
        print('  columns:', result[2])


def universal_checks(pi):
    assert all(s.expand(q) == 0 for q in base.jacobi(pi))
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    assert s.expand(pf-b*d*(2*parameter*a*c-c*c+2*d)) == 0
    constant = shared.engine_bivector(pi, {parameter: 0})
    direction = shared.engine_bivector(pi.diff(parameter), {})
    v0, v1 = engine.coordinates(constant), engine.coordinates(direction)
    assert len(v0) == len(v1) == 84
    mixed = s.Matrix(8, 8, v0[10:74])+parameter*s.Matrix(8, 8, v1[10:74])
    assert mixed.extract([0, 1, 2], [0, 1, 4]).det() == -3*parameter
    assert all(mixed[i, j] == 0 for i in range(3, 8) for j in range(8))
    h = s.diag(-1, 1, 0)
    diag = s.diag(1, 0, -1)
    n = base.E(0, 1)+base.E(1, 2)
    expected = base.bivector(parameter*a*h+n, b*diag, -parameter*c*d)
    expected[0, 1], expected[1, 0] = a*b, -a*b
    assert all(s.expand(q) == 0 for q in expected-pi)
    print('All-parameter Jacobi, global84, Pfaffian and generic mixed rank three: PASS')
    return direction


def support_checks():
    vec = lambda matrix: s.Matrix(9, 1, list(matrix))
    left = [base.target[0], base.target[1], base.target[2]]
    right = [s.diag(-1, 1, 0), s.diag(1, 0, -1), base.E(0, 1)+base.E(1, 2)]
    for name, support, expected in [('left Lie', left, 3), ('right non-Lie', right, 4)]:
        span = s.Matrix.hstack(*(vec(matrix) for matrix in support))
        brackets = [vec(x*y-y*x) for i, x in enumerate(support) for y in support[i+1:]]
        assert span.rank() == 3
        assert s.Matrix.hstack(span, *brackets).rank() == expected
        print(f'{name}: support dimension 3, bracket-added dimension {expected} PASS')


def component_certificate(pi, direction, show):
    point = shared.engine_bivector(pi, {parameter: 3})
    assert not engine.jacobi(point)
    jacobian = s.Matrix(engine.derivative_matrix(point))
    tangent = s.Matrix(engine.parameter_matrix(point, [direction, point]))
    assert jacobian*tangent == s.zeros(160, 18)
    certificate('Full Jacobi', jacobian, 68, 24, show)
    certificate('Actual parameter + G + scale', tangent, 16, 52, show)
    assert exact_rank(engine.parameter_matrix(point, [])) == 14
    assert exact_rank(engine.parameter_matrix(point, [point])) == 15
    permutation = s.zeros(4)
    for row, col in enumerate((2, 3, 0, 1)):
        permutation[row, col] = 1
    swapped = (permutation*pi*permutation.T).subs(
        {a: c, b: d, c: a, d: b}, simultaneous=True)
    assert all(s.expand(q) == 0 for q in base.jacobi(swapped))
    swapped_point = shared.engine_bivector(swapped, {parameter: 3})
    assert not engine.jacobi(swapped_point)
    assert len(engine.coordinates(swapped_point)) == 84
    print('Integer JD=0; G orbit 14, G+scale 15, actual swept family 16; factor exchange PASS')


def main(show=False):
    pi = family()
    direction = universal_checks(pi)
    support_checks()
    component_certificate(pi, direction, show)
    print('Two smooth-general-point 16-dimensional triangle/non-Lie components: PASS')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
