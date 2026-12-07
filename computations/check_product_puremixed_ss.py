"""Two 17-dimensional SS branches and their full ordinary-crossing point.

2026-12-07 / v0.36.  The universal six-parameter tensor has Jacobi ideal
(w*(u-v)).  Exact rank certificates and an actual nodal family supply the
formal-local proof given in product_puremixed_ss.tex; rank data alone do not.
"""
from argparse import ArgumentParser
from itertools import combinations

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as engine
import check_product_puremixed_rankthree as ranks

a, b, c, d = ranks.COORDS
COORDS = (a, b, c, d)
lam, kappa, mu, u, v, w = s.symbols('lambda kappa mu u v w')
PARAMETERS = (lam, kappa, mu, u, v, w)


def family():
    values = [u*a*b,
              (lam+kappa+w*b*d)*a*c+mu*b*d,
              (kappa-v+w*b*d)*a*d,
              (kappa+u+w*b*d)*b*c,
              (kappa+w*b*d)*b*d,
              v*c*d]
    result = s.zeros(4)
    for (i, j), value in zip(engine.PAIRS, values):
        result[i, j], result[j, i] = value, -value
    return result


def zero(expressions):
    assert all(s.cancel(s.expand(value)) == 0 for value in expressions)


def jacobi(matrix):
    return [s.expand(sum(
        matrix[i, h]*s.diff(matrix[j, k], COORDS[h])
        + matrix[j, h]*s.diff(matrix[k, i], COORDS[h])
        + matrix[k, h]*s.diff(matrix[i, j], COORDS[h])
        for h in range(4))) for i, j, k in combinations(range(4), 3)]


def dictionary(matrix, substitutions=None):
    return ranks.engine_bivector(matrix, substitutions or {})


def exact_rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def certificate(name, matrix, expected, minor, show):
    matrix = s.Matrix(matrix)
    values = matrix.tolist()
    result = engine.rank_certificate(values)
    assert result[0] == expected and result[3] == minor
    assert exact_rank(matrix) == expected
    print(f'{name}: exact QQ rank {expected}, nonzero minor {minor} mod101 PASS')
    if show:
        print('  rows:', result[1])
        print('  columns:', result[2])


def universal_identities(matrix):
    obstruction = [a*b**2*c*d, a*b**2*d**2, a*b*c*d**2, b**2*c*d**2]
    zero([value-w*(u-v)*q for value, q in zip(jacobi(matrix), obstruction)])
    pfaffian = matrix[0, 1]*matrix[2, 3]-matrix[0, 2]*matrix[1, 3]+matrix[0, 3]*matrix[1, 2]
    zero([pfaffian-b*d*(kappa+w*b*d)*((-lam+u-v)*a*c-mu*b*d)])
    directions = [dictionary(matrix.diff(value)) for value in PARAMETERS]
    assert all(len(engine.coordinates(value)) == 84 for value in directions)
    mixed = s.zeros(8)
    for parameter, value in zip(PARAMETERS, directions):
        mixed += parameter*s.Matrix(8, 8, engine.coordinates(value)[10:74])
    indices = [0, 1, 4, 7]
    block = mixed.extract(indices, indices)
    expected = s.Matrix([[lam+kappa, kappa-v, 0, 0],
                         [kappa+u, kappa, 0, 0],
                         [0, 0, mu, 0], [0, 0, 0, w]])
    zero(block-expected)
    assert all(mixed[i, j] == 0 for i in range(8) for j in range(8)
               if i not in indices or j not in indices)
    zero([block[:3, :3].det()-mu*(kappa*(lam-u+v)+u*v),
          block.subs(v, u).det()-mu*w*(kappa*lam+u*u)])

    # The two actual linear Poisson families and their factor-exchange symmetry.
    zero(jacobi(matrix.subs(w, 0)))
    zero(jacobi(matrix.subs(v, u)))
    permutation = s.zeros(4)
    for row, col in enumerate((2, 3, 0, 1)):
        permutation[row, col] = 1
    swapped = (permutation*matrix*permutation.T).subs(
        {a: c, b: d, c: a, d: b}, simultaneous=True)
    expected_swap = matrix.subs({lam: -lam, kappa: -kappa, mu: -mu,
                                u: v, v: u, w: -w}, simultaneous=True)
    zero(swapped-expected_swap)
    print('Universal global84, Jacobi ideal w(u-v), Pfaffian, mixed-rank blocks, exchange: PASS')


def component_points(matrix, show):
    first = matrix.subs(w, 0)
    second = matrix.subs(v, u)
    rule = {lam: 2, kappa: 3, mu: 5, u: 7, v: 11, w: 13}
    for name, expression, parameters, expected_mixed, minors in (
            ('F3', first, (kappa, lam, mu, u, v), 3, (39, 84)),
            ('F4', second, (kappa, lam, mu, u, w), 4, (15, 82))):
        point = dictionary(expression, rule)
        directions = [dictionary(expression.diff(value)) for value in parameters]
        assert not engine.jacobi(point)
        full = engine.coordinates(point)
        assert exact_rank(s.Matrix(8, 8, full[10:74])) == expected_mixed
        jacobian = s.Matrix(engine.derivative_matrix(point))
        tangent = s.Matrix(engine.parameter_matrix(point, directions))
        assert jacobian*tangent == s.zeros(160, 21)
        certificate(name+' Jacobi', jacobian, 67, minors[0], show)
        certificate(name+' actual family', tangent, 17, minors[1], show)
    print('Both actual irreducible swept families have dimension 17 and smooth full-scheme points: PASS')


def crossing_point(matrix, show):
    origin = {lam: 2, kappa: 3, mu: 5, u: 0, v: 0, w: 0}
    point = dictionary(matrix, origin)
    directions = [dictionary(matrix.diff(value)) for value in PARAMETERS]
    jacobian = s.Matrix(engine.derivative_matrix(point))
    full_tangent = s.Matrix(engine.parameter_matrix(point, directions))
    base_tangent = s.Matrix(engine.parameter_matrix(point, directions[:3]))
    assert jacobian*full_tangent == s.zeros(160, 22)
    assert exact_rank(base_tangent) == 15
    certificate('SS Jacobi', jacobian, 66, 10, show)
    certificate('SS actual nodal-family tangent', full_tangent, 18, 16, show)
    obstruction = s.Matrix(engine.coordinates(
        engine.jacobi_derivative(directions[3], directions[5]),
        engine.TARGET, engine.TKEYS))
    certificate('SS Jacobi plus nonzero quadratic obstruction',
                jacobian.row_join(obstruction), 67, 97, show)
    assert not engine.jacobi(point)
    print('Actual node family, tangent isomorphism, and a nonzero quadratic relation: PASS')


def all_ss_membership(matrix):
    alpha, beta, gamma, delta, zeta = s.symbols('alpha beta gamma delta zeta')
    coefficients = s.Matrix([[alpha, beta, 0], [gamma, delta, 0], [0, 0, zeta]])
    old = ranks.pure_tensor(ranks.SUPPORTS['s'], ranks.SUPPORTS['s'], coefficients)
    h, j = gamma/(3*alpha), beta/(3*alpha)
    source = s.Matrix([[1, h], [0, 1]])
    target = s.Matrix([[1, j], [0, 1]])
    assert source.det() == target.det() == 1
    derivative = s.diag(source, target)
    pushed = (derivative*old*derivative.T).subs({a: a-h*b, c: c-j*d}, simultaneous=True)
    expected = matrix.subs({lam: 9*alpha, kappa: 9*zeta,
                           mu: delta-beta*gamma/alpha, u: 0, v: 0, w: 0})
    zero(pushed-expected)
    print('All alpha!=0 SS tensors: exact two-factor projective shear to the common family; remaining alpha=0 follows by closure.')


def main(show=False):
    matrix = family()
    universal_identities(matrix)
    component_points(matrix, show)
    crossing_point(matrix, show)
    all_ss_membership(matrix)
    print('PASS: two 17-dimensional components, full ordinary-crossing local ring, and all SS membership.')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
