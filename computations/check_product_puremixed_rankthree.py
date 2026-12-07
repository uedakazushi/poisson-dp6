"""Pure mixed tensor rank three: four supports and eight exact normal families.

2026-12-07 / v0.35.  Uses SymPy and the common 84-coefficient engine.
All parameters are retained in Jacobi/Pfaffian identities.  Optional tangent
ranks describe the displayed points, not component membership or smoothness.
"""
from argparse import ArgumentParser
from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as cp

a, b, c, d = s.symbols('a b c d')
COORDS = (a, b, c, d)
alpha, beta, gamma, delta, tau, sigma, zeta = s.symbols(
    'alpha beta gamma delta tau sigma zeta')
PARAMETERS = (alpha, beta, gamma, delta, tau, sigma, zeta)


def elementary(i, j):
    result = s.zeros(3)
    result[i, j] = 1
    return result


Z = elementary(0, 1)
P = elementary(0, 2)
Q = elementary(2, 1)
H = s.diag(1, 1, -2)
D = s.diag(-1, 2, -1)
C = s.diag(-2, 1, 1)
SUPPORTS = {'n': (Z, P, Q), 'a': (Z, P, H),
            'b': (H, Q, Z), 's': (D, elementary(1, 2), C)}
INSIDE = s.Matrix([[alpha, beta, tau], [gamma, delta, 0], [sigma, 0, 0]])
OUTSIDE = s.Matrix([[alpha, beta, 0], [gamma, delta, 0], [0, 0, zeta]])
POINT = dict(zip(PARAMETERS, (2, 3, 7, 11, 5, 13, 17)))


def field(matrix, first, second):
    col = matrix * s.Matrix([1, first, second])
    return s.Matrix([col[1] - first*col[0], col[2] - second*col[0]])


def bracket(left, right):
    return left*right - right*left


def zero(matrix):
    assert all(s.expand(entry) == 0 for entry in matrix)


def polynomial_kernel(expressions, variables):
    polynomials = [s.Poly(expr, *variables) for expr in expressions]
    monomials = sorted(set().union(*(set(poly.monoms()) for poly in polynomials)))
    matrix = s.Matrix([[poly.coeff_monomial(mon) for poly in polynomials]
                       for mon in monomials])
    return matrix.nullspace()


def pure_tensor(left, right, coefficients):
    source = s.Matrix.hstack(*(field(m, a, b) for m in left))
    target = s.Matrix.hstack(*(field(m, c, d) for m in right))
    mixed = (source*coefficients*target.T).applyfunc(s.expand)
    result = s.zeros(4)
    result[:2, 2:] = mixed
    result[2:, :2] = -mixed.T
    return result


def check_jacobi(bivector):
    for i, j, k in combinations(range(4), 3):
        expr = sum(
            bivector[i, h]*s.diff(bivector[j, k], COORDS[h])
            + bivector[j, h]*s.diff(bivector[k, i], COORDS[h])
            + bivector[k, h]*s.diff(bivector[i, j], COORDS[h])
            for h in range(4))
        assert s.expand(expr) == 0, (i, j, k, s.factor(expr))


def engine_bivector(bivector, substitutions):
    result = {}
    for i, j in combinations(range(4), 2):
        polynomial = s.Poly(s.expand(bivector[i, j].subs(substitutions)), *COORDS)
        assert all(value.is_Integer for _, value in polynomial.terms())
        sparse = {mon: int(value) for mon, value in polynomial.terms() if value}
        if sparse:
            result[i, j] = sparse
    cp.coordinates(result)
    return result


def support_certificates():
    h, zz, pp, qq = s.symbols('h zz pp qq')
    centralizer = s.Matrix([[h, zz, pp], [0, h, 0], [0, qq, -2*h]])
    zero(bracket(Z, centralizer))
    zero(bracket(P, centralizer) - (qq*Z - 3*h*P))
    zero(bracket(H, P) - 3*P)
    zero(bracket(H, Q) + 3*Q)
    zero(bracket(P, Q) - Z)
    # The full traceless centralizer is exactly this four-dimensional space.
    entries = s.symbols('m:8')
    matrix = s.Matrix([[entries[0], entries[1], entries[2]],
                       [entries[3], entries[4], entries[5]],
                       [entries[6], entries[7], -entries[0]-entries[4]]])
    equations = list(bracket(Z, matrix))
    coeffs, rhs = s.linear_eq_to_matrix(equations, entries)
    assert rhs == s.zeros(9, 1) and len(coeffs.nullspace()) == 4

    for name, basis in SUPPORTS.items():
        fields = [field(m, a, b) for m in basis]
        wedges = [s.det(s.Matrix.hstack(fields[i], fields[j]))
                  for i, j in combinations(range(3), 2)]
        assert polynomial_kernel(wedges, (a, b)) == [s.Matrix([1, 0, 0])]
        brackets = [bracket(basis[i], basis[j])
                    for i, j in combinations(range(3), 2)]
        assert s.Matrix.hstack(*(value.reshape(9, 1) for value in brackets)).rank() == 1
        centre_index = 0 if name in ('n', 'a') else 2
        assert all(bracket(basis[centre_index], value) == s.zeros(3) for value in basis)
        print(name + ': unique wedge-zero plane, bracket rank 1, centre verified')

    # The two linear Jacobi conditions on an invertible 3-by-3 tensor.
    entries = s.symbols('r:9')
    general = s.Matrix(3, 3, entries)
    for left_centre, right_centre, expected in ((0, 0, INSIDE), (2, 2, OUTSIDE)):
        conditions = [general[2, j] for j in range(3) if j != right_centre]
        conditions += [general[i, 2] for i in range(3) if i != left_centre]
        vanish = set(conditions)
        pattern = general.subs(dict.fromkeys(vanish, 0))
        assert [(i, j) for i in range(3) for j in range(3) if pattern[i, j]] == [
            (i, j) for i in range(3) for j in range(3) if expected[i, j]]
    for left_centre, right_centre in ((0, 2), (2, 0)):
        conditions = [general[2, j] for j in range(3) if j != right_centre]
        conditions += [general[i, 2] for i in range(3) if i != left_centre]
        assert general.subs(dict.fromkeys(conditions, 0)).det() == 0
    assert s.expand(INSIDE.det() + tau*delta*sigma) == 0
    assert s.expand(OUTSIDE.det() - zeta*(alpha*delta-beta*gamma)) == 0
    print('two linear matrix patterns; all mixed centre-position pairs excluded')


def expected_pfaffians():
    return {
        'nn': a**3*c**3*tau*sigma,
        'na': -3*a**3*c**2*d*tau*sigma,
        'an': -3*a**2*b*c**3*tau*sigma,
        'aa': 9*a**2*b*c**2*d*tau*sigma,
        'bb': -a**2*c**2*zeta*(a*c*delta-3*a*d*gamma-3*b*c*beta+9*b*d*alpha),
        'bs': 3*a**2*d*zeta*(-3*a*c*gamma-a*d*delta+9*b*c*alpha+3*b*d*beta),
        'sb': 3*b*c**2*zeta*(-3*a*c*beta+9*a*d*alpha-b*c*delta+3*b*d*gamma),
        'ss': -9*b*d*zeta*(9*a*c*alpha+3*a*d*beta+3*b*c*gamma+b*d*delta),
    }


def exact_rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def tangent_spaces(name, point, parameters):
    jacobian = cp.derivative_matrix(point)
    family = cp.parameter_matrix(point, parameters)
    assert cp.annihilates(jacobian, family)
    rank_j = exact_rank(jacobian)
    rank_d = exact_rank(family)
    cert_j = cp.rank_certificate(jacobian)
    cert_d = cp.rank_certificate(family)
    assert rank_j == cert_j[0] and rank_d == cert_d[0]
    print(f'  {name}: exact QQ ranks J={rank_j}, family+G={rank_d}; '
          f'tangent dimension {84-rank_j}; minors mod101={cert_j[3]}/{cert_d[3]}')


def ss_obstruction():
    """Exact transverse quadratic obstruction at the displayed ss point.

    This computes the quadratic obstruction map, not the full local ring.
    The full local ring and membership are established separately in
    check_product_puremixed_ss.py and the corresponding manuscript section.
    """
    bivector = pure_tensor(SUPPORTS['s'], SUPPORTS['s'], OUTSIDE)
    point = engine_bivector(bivector, POINT)
    parameters = [engine_bivector(bivector.diff(value), {})
                  for value in PARAMETERS if value in OUTSIDE.free_symbols]
    jacobian = s.Matrix(cp.derivative_matrix(point))
    family = s.Matrix(cp.parameter_matrix(point, parameters))
    dictionaries = ({2: 7, 5: 6, 18: 6, 22: 3},
                    {73: 1},
                    {11: -6, 43: -7, 76: 3, 79: 6})
    normal_points = [cp.sum_objects((value, cp.BASIS[index])
                                   for index, value in terms.items())
                     for terms in dictionaries]
    normal = s.Matrix.hstack(*(s.Matrix(cp.coordinates(value))
                              for value in normal_points))
    assert jacobian*normal == s.zeros(160, 3)
    assert exact_rank(jacobian) == 66
    assert exact_rank(family) == 15
    assert exact_rank(family.row_join(normal)) == 18

    # Quadratic monomial order: x0^2, x0*x1, x0*x2, x1^2, x1*x2, x2^2.
    quadratics = []
    for i in range(3):
        for j in range(i, 3):
            value = (cp.jacobi(normal_points[i]) if i == j else
                     cp.jacobi_derivative(normal_points[i], normal_points[j]))
            quadratics.append(s.Matrix(cp.coordinates(value, cp.TARGET, cp.TKEYS)))
    vanishing_classes = s.Matrix.hstack(
        quadratics[0], quadratics[2], quadratics[3], quadratics[5],
        quadratics[1] + quadratics[4])
    assert exact_rank(jacobian.row_join(vanishing_classes)) == 66
    augmented = jacobian.row_join(quadratics[1])
    assert exact_rank(augmented) == 67
    certificate = cp.rank_certificate(augmented.tolist())
    assert certificate[0] == 67

    # The form descends through the actual 15-dimensional family tangent.
    # Its polarization with each extra direction is zero in coker(J).
    family_points = parameters + [cp.lie_derivative(value, point) for value in cp.V]
    cross = [s.Matrix(cp.coordinates(cp.jacobi_derivative(left, right),
                                    cp.TARGET, cp.TKEYS))
             for left in family_points for right in normal_points]
    assert exact_rank(jacobian.row_join(s.Matrix.hstack(*cross))) == 66
    print('ss transverse normal columns in the global84 basis:', dictionaries)
    print('ss: exact quadratic obstruction x1*(x0-x2); nonzero rank-67 minor '
          f'{certificate[3]} mod101; all other quadratic classes vanish')
    print('This computes the transverse quadratic obstruction. See '
          'check_product_puremixed_ss.py for the actual branches and full-local-ring certificates.')


def main(with_tangent_spaces=False):
    support_certificates()
    expected = expected_pfaffians()
    for group, coefficients in ((('n', 'a'), INSIDE), (('b', 's'), OUTSIDE)):
        for left, right in product(group, repeat=2):
            name = left + right
            bivector = pure_tensor(SUPPORTS[left], SUPPORTS[right], coefficients)
            check_jacobi(bivector)
            pfaffian = -bivector[0, 2]*bivector[1, 3] + bivector[0, 3]*bivector[1, 2]
            assert s.expand(pfaffian - expected[name]) == 0
            point = engine_bivector(bivector, POINT)
            assert not cp.jacobi(point)
            coordinates = cp.coordinates(point)
            assert not any(coordinates[:10] + coordinates[74:])
            mixed = [coordinates[10+8*i:18+8*i] for i in range(8)]
            assert exact_rank(mixed) == cp.rank_certificate(mixed)[0] == 3
            assert expected[name].subs(POINT) != 0
            print(name + ': universal Jacobi/Pfaffian, global84, mixed rank 3 PASS')
            if with_tangent_spaces:
                parameters = [engine_bivector(bivector.diff(value), {})
                              for value in PARAMETERS if value in coefficients.free_symbols]
                tangent_spaces(name, point, parameters)
    print('PASS: all eight pure mixed rank-three normal families')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--tangent-spaces', action='store_true')
    parser.add_argument('--ss-obstruction', action='store_true')
    arguments = parser.parse_args()
    main(arguments.tangent_spaces)
    if arguments.ss_obstruction:
        ss_obstruction()
