"""Pure-mixed rank five with one Borel support.

2026-12-10 / v0.59.  Keeps all 40 coefficients on the unrestricted target
support.  Checks the complete Jacobi reduction, actual source/target
conjugations, both constant-rank linear solution spaces, and polynomial
Poisson deformations from the two normal families to the known maximal-
parabolic locus.  Exhaustiveness is proved geometrically in the manuscript;
the other support is never assumed to be a Lie algebra.
"""
from itertools import combinations

import sympy as s

import check_product as cp
import check_product_casimir_components as casimir
import check_product_puremixed_rankthree as ranks
from check_product_puremixed_ss import jacobi
from check_product_puremixed_support_reduction import (
    coefficient_matrix, exact_rank, matrix_basis)


a, b, c, d = ranks.COORDS
E = ranks.elementary
D0 = s.diag(s.Rational(2, 3), -s.Rational(1, 3), -s.Rational(1, 3))
D1 = s.diag(-s.Rational(1, 3), s.Rational(2, 3), -s.Rational(1, 3))
H = s.diag(1, 1, -2)
LEFT = [D0, D0+D1, E(0, 1), E(1, 2), E(0, 2)]
tau, q, omega, eps = s.symbols('tau q omega eps')


def zero(entries):
    assert all(s.cancel(value) == 0 for value in entries)


def conjugate(g, matrix):
    return (g*matrix*g.inv()).applyfunc(s.cancel)


def wedge(left, right):
    return s.expand(s.det(s.Matrix.hstack(
        ranks.field(left, c, d), ranks.field(right, c, d))))


def coefficients(expressions):
    return [value for expression in expressions
            for value in s.Poly(s.expand(expression), c, d).coeffs()]


def tensor_coefficients(left, right):
    return sum((x.reshape(9, 1)*y.reshape(9, 1).T
                for x, y in zip(left, right)), s.zeros(9))


def conditions(right):
    u, v, x, y, z = right
    return (coefficients([wedge(u, x), wedge(v, y),
                          wedge(u+v, z)+wedge(x, y)])
            + list(ranks.bracket(u, v))
            + list(ranks.bracket(v, x))
            + list(ranks.bracket(u+v, y))
            + list(ranks.bracket(v, z)-ranks.bracket(x, y))
            + list(ranks.bracket(y, z)))


def full_40_reduction():
    variables = s.symbols('r:40')
    basis = matrix_basis()
    matrix = s.Matrix(5, 8, variables)
    right = [sum((matrix[i, j]*basis[j] for j in range(8)), s.zeros(3))
             for i in range(5)]
    tensor = ranks.pure_tensor(LEFT, basis, matrix)
    actual = [value for expression in jacobi(tensor)
              for value in s.Poly(expression, a, b, c, d).coeffs()]
    expected = conditions(right)
    combined, _ = coefficient_matrix(actual+expected, variables)
    lhs = combined[:len(actual), :]
    rhs = combined[len(actual):, :]
    dimension = exact_rank(combined)
    assert exact_rank(lhs) == exact_rank(rhs) == dimension

    # No omitted coefficients occur in the source wedge comparison.
    source_fields = [ranks.field(x, a, b) for x in LEFT]
    expected_wedges = [a*b, 0, b*b, 0, -a*a*b,
                       b*b, -a*b*b, a*b*b, 0, -b**3]
    for (i, j), expected_wedge in zip(combinations(range(5), 2), expected_wedges):
        assert s.expand(s.det(s.Matrix.hstack(
            source_fields[i], source_fields[j]))-expected_wedge) == 0
    print('One-sided Borel: all 40 target coefficients, equal full Jacobi '
          f'and eight-condition coefficient spans (rank {dimension}): PASS')


def actual_conjugations():
    lam, cc, dd, ee, ff, ell, mm = s.symbols('lam cc dd ee ff ell mm')
    u = lam*D0+cc*E(0, 2)
    v = lam*D1+dd*E(1, 2)
    x = ell*D0+mm*E(0, 2)
    y = ee*E(1, 0)+ff*D1+(cc*ee+dd*ff)/lam*E(1, 2)
    g = s.eye(3)+cc/lam*E(0, 2)+dd/lam*E(1, 2)
    mm_prime = mm-ell*cc/lam
    expected = [lam*D0, lam*D1, ell*D0+mm_prime*E(0, 2),
                ee*E(1, 0)+ff*D1]
    for original, normalized in zip((u, v, x, y), expected):
        zero(conjugate(g, original)-normalized)
    diagonal = s.diag(1, lam/ee, mm_prime/lam)
    for original, normalized in zip(expected,
                                    [D0, D1, ell/lam*D0+E(0, 2),
                                     E(1, 0)+ff/lam*D1]):
        zero(conjugate(diagonal, original)/lam-normalized)

    gg = s.symbols('gg')
    diagonal = s.diag(1/cc, 1/dd, 1)
    original = [cc*E(0, 2), dd*E(1, 2), ell*D0+mm*E(0, 2),
                ee*E(1, 0)-cc*ee/dd*D1+gg*E(1, 2)]
    expected = [E(0, 2), E(1, 2), ell*D0+mm/cc*E(0, 2),
                cc*ee/dd*(E(1, 0)-D1)+gg/dd*E(1, 2)]
    for original_matrix, normalized in zip(original, expected):
        zero(conjugate(diagonal, original_matrix)-normalized)

    zz = s.symbols('z:8')
    z = s.Matrix([[zz[0], zz[1], zz[2]], [zz[3], zz[4], zz[5]],
                  [zz[6], zz[7], -zz[0]-zz[4]]])
    ell, oo, nn, mm, gg = s.symbols('ell oo nn mm gg')
    source = (s.eye(3)+oo*E(1, 2))*(s.eye(3)+ell*E(0, 1))
    right = [D0, D1, ell*D0+E(0, 2), E(1, 0)+oo*D1, z]
    expected = [D0, D1, E(0, 2), E(1, 0), z+ell*right[3]-oo*E(0, 2)]
    zero(tensor_coefficients([conjugate(source, x) for x in LEFT], right)
         - tensor_coefficients(LEFT, expected))

    source = (s.diag(1, ell, ell*nn)*(s.eye(3)+gg*E(1, 2))
              * (s.eye(3)+mm*E(0, 1)))
    right = [E(0, 2), E(1, 2), ell*D0+mm*E(0, 2),
             nn*(E(1, 0)-D1)+gg*E(1, 2), z]
    expected = [E(0, 2), E(1, 2), D0, E(1, 0)-D1,
                (z+mm*right[3]-gg*ell*D0)/(ell*nn)]
    zero(tensor_coefficients([conjugate(source, x) for x in LEFT], right)
         - tensor_coefficients(LEFT, expected))
    print('Both exhaustive frame types: actual target conjugations, '
          'source unipotents and source diagonal normalizations: PASS')


def normal_family(kind):
    if kind == 'ss':
        return [D0, D1, E(0, 2), E(1, 0), tau*H-E(1, 2)+q*E(2, 0)]
    assert kind == 'nil'
    z = s.Matrix([[-2*tau, 0, omega], [-3*tau, tau, omega], [-1, 0, tau]])
    return [E(0, 2), E(1, 2), D0, E(1, 0)-D1, z]


def complete_linear_solutions():
    variables = s.symbols('z:8')
    z = s.Matrix([[variables[0], variables[1], variables[2]],
                  [variables[3], variables[4], variables[5]],
                  [variables[6], variables[7], -variables[0]-variables[4]]])
    for kind, parameters, selected in [('ss', (tau, q), (0, 4, 2, 3, 5)),
                                        ('nil', (tau, omega), (2, 5, 0, 3, 6))]:
        right = normal_family(kind)
        expressions = conditions(right[:4]+[z])
        matrix, rhs = s.linear_eq_to_matrix(expressions, variables)
        assert exact_rank(matrix) == exact_rank(matrix.row_join(rhs)) == 6
        zero(conditions(right))
        solution = s.Matrix([right[4][i, j] for i, j in
                            ((0, 0), (0, 1), (0, 2), (1, 0),
                             (1, 1), (1, 2), (2, 0), (2, 1))])
        zero(matrix*solution-rhs)
        assert exact_rank(solution.jacobian(parameters)) == 2
        columns = s.Matrix.hstack(*(x.reshape(9, 1) for x in right))
        determinant = s.factor(columns[list(selected), :].det())
        assert determinant.is_Rational and determinant != 0
        ranks.check_jacobi(ranks.pure_tensor(LEFT, right, s.eye(5)))
    print('Both normalized all-eight-coefficient systems: constant rank six, '
          'complete affine two-parameter solutions, mixed rank five and '
          'universal direct Jacobi: PASS')


def polynomial_deformations():
    parabolic_left = [D0, D0+D1, E(0, 1), E(1, 0), E(0, 2), E(1, 2)]
    p = tau*H-eps*q*E(0, 1)-E(1, 2)+q*E(2, 0)
    r = E(1, 0)+3*eps*tau*E(0, 1)-eps*E(0, 2)+eps*q*E(2, 1)
    parabolic_right = [D0, D1, E(0, 2), eps*E(0, 1), p, r]
    parabolic_tensor = ranks.pure_tensor(parabolic_left, parabolic_right, s.eye(6))
    ranks.check_jacobi(parabolic_tensor)
    zero(parabolic_tensor.subs(eps, 0)
         - ranks.pure_tensor(LEFT, normal_family('ss'), s.eye(5)))
    columns = s.Matrix.hstack(*(x.reshape(9, 1) for x in parabolic_right))
    determinant = s.factor(columns[[0, 4, 2, 1, 5, 3], :].det())
    assert determinant == -eps/3

    z = s.Matrix([[-2*tau+eps*omega/3, 0, omega],
                  [-3*tau, tau+eps*omega/3, omega],
                  [-1+3*eps*tau, 0, tau-2*eps*omega/3]])
    right = [E(0, 2)+eps*D0, E(1, 2)+eps*D1, D0, E(1, 0)-D1, z]
    tensor = ranks.pure_tensor(LEFT, right, s.eye(5))
    ranks.check_jacobi(tensor)
    zero(tensor.subs(eps, 0)
         - ranks.pure_tensor(LEFT, normal_family('nil'), s.eye(5)))
    zero(conditions(right))
    columns = s.Matrix.hstack(*(x.reshape(9, 1) for x in right))
    # For every fixed (tau, omega), this minor is nonzero at eps=0;
    # hence mixed rank remains five on a dense open set of the epsilon line.
    determinant = s.factor(columns[[2, 5, 0, 3, 6], :].det())
    assert determinant.subs(eps, 0) == -s.Rational(2, 3)
    print('Polynomial Poisson deformations: every semisimple normal point '
          'to mixed-six maximal-parabolic, every nilpotent normal point '
          'to the semisimple case, with uniform specializations: PASS')


def casimir_rankfive_boundary():
    family = casimir.standard_same_family()
    engine_matrices = [D1, -D0-D1, E(1, 0), E(2, 0), E(1, 2), E(2, 1),
                       -E(0, 1), -E(0, 2)]
    supports = ([0, 1, 4, 6, 7], [0, 1, 2, 3, 5])
    for sign in (1, -1):
        point = cp.sum_objects(zip((1, sign, -sign), family))
        mixed = s.Matrix(8, 8, cp.coordinates(point)[10:74])
        assert mixed.rank() == 5
        row_support = [i for i in range(8) if any(mixed.row(i))]
        col_support = [i for i in range(8) if any(mixed.col(i))]
        assert (row_support, col_support) == (supports if sign == 1 else supports[::-1])
    plus = cp.sum_objects(zip((1, 1, -1), family))
    mixed = s.Matrix(8, 8, cp.coordinates(plus)[10:74])
    permutation = s.Matrix.hstack(s.eye(3)[:, 2], s.eye(3)[:, 0], s.eye(3)[:, 1])
    target = s.diag(1, -1, -1)*permutation
    transformed = ranks.pure_tensor(
        engine_matrices, [conjugate(target, x) for x in engine_matrices], mixed)
    normal = ranks.pure_tensor(LEFT, normal_family('ss'), s.eye(5)).subs({tau: 0, q: 0})
    zero(transformed+2*normal)
    print('Pure same-Casimir mixed-five specializations: opposite Borel '
          'supports and an actual conjugacy to the zero-parameter '
          'semisimple normal point: PASS')


def main():
    full_40_reduction()
    actual_conjugations()
    complete_linear_solutions()
    polynomial_deformations()
    casimir_rankfive_boundary()


if __name__ == '__main__':
    main()
