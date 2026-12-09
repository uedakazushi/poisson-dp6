"""Jacobi exclusions for five-dimensional pure mixed supports.

2026-12-10 / v0.60.  Six normal supports retain all 40 target coefficients.
The equal quadratic coefficient spans prove equality of the displayed full
Jacobi systems without localization.  Universal source brackets also check
that an actual five-dimensional support containing h_p must stabilize p.
Geometric exhaustiveness and component membership use the manuscript and
its dependencies; finite normal-form checks alone do not prove them.
"""
from itertools import combinations

import sympy as s

import check_product_puremixed_rankthree as ranks
from check_product_puremixed_ss import jacobi, zero
from check_product_puremixed_support_reduction import (
    coefficient_matrix, exact_rank, matrix_basis)

a, b, c, d = ranks.COORDS
E = ranks.elementary
H = s.diag(s.Rational(2, 3), -s.Rational(1, 3), -s.Rational(1, 3))
D1 = s.diag(-s.Rational(1, 3), s.Rational(2, 3), -s.Rational(1, 3))
D2 = s.diag(-s.Rational(1, 3), -s.Rational(1, 3), s.Rational(2, 3))
K = s.diag(0, 1, -1)
P, Q, U, V, R, T = E(0, 1), E(0, 2), E(1, 2), E(2, 1), E(1, 0), E(2, 0)
PAIRS = tuple(combinations(range(5), 2))


def wedge(left, right):
    return s.expand(s.det(s.Matrix.hstack(ranks.field(left, c, d),
                                         ranks.field(right, c, d))))


def coefficients(expressions):
    return [value for expression in expressions
            for value in s.Poly(s.expand(expression), c, d).coeffs()]


def matrix_coordinates(matrix):
    positions = ((0, 0), (0, 1), (0, 2), (1, 0),
                 (1, 1), (1, 2), (2, 0), (2, 1))
    return s.Matrix([matrix[i, j] for i, j in positions])


def columns(matrices):
    return s.Matrix.hstack(*(matrix_coordinates(value) for value in matrices))


def brackets(matrices):
    return [ranks.bracket(left, right) for left, right in combinations(matrices, 2)]


def block_conditions(kind, target):
    aa, bb, cc, dd, ee = target
    if kind == 'point':
        exterior = [wedge(aa, bb)+wedge(cc, ee),
                    wedge(aa, cc)+wedge(bb, dd), wedge(dd, ee)]
        pairs = ((aa, dd), (aa, ee), (bb, dd), (bb, ee),
                 (cc, dd), (cc, ee), (dd, ee))
        commutators = [ranks.bracket(left, right) for left, right in pairs]
    else:
        assert kind == 'line'
        exterior = [wedge(aa, bb)+wedge(cc, dd),
                    wedge(aa, cc)+wedge(bb, ee), wedge(dd, ee)]
        commutators = [ranks.bracket(aa, bb)-ranks.bracket(cc, dd),
                       ranks.bracket(aa, cc)-ranks.bracket(bb, ee),
                       ranks.bracket(aa, dd), ranks.bracket(aa, ee),
                       ranks.bracket(bb, cc), ranks.bracket(dd, ee)]
    return coefficients(exterior)+[value for matrix in commutators for value in matrix]


def special_affine_conditions(kind, target):
    aa, bb, cc, dd, ee = target
    exterior = [wedge(aa, bb), wedge(aa, cc), wedge(bb, cc)]
    commutators = [ranks.bracket(aa, bb), ranks.bracket(aa, cc),
                   ranks.bracket(bb, cc)]
    if kind == 'point':
        exterior += [wedge(aa, dd)+wedge(cc, ee),
                     wedge(aa, ee)-wedge(bb, dd)]
        commutators += [ranks.bracket(cc, dd),
                        ranks.bracket(cc, ee)-2*ranks.bracket(aa, dd),
                        ranks.bracket(bb, dd)+2*ranks.bracket(aa, ee),
                        ranks.bracket(bb, ee)]
    else:
        assert kind == 'line'
        exterior += [wedge(aa, dd)+wedge(bb, ee),
                     -wedge(aa, ee)+wedge(cc, dd)]
        commutators += [ranks.bracket(aa, dd)+ranks.bracket(bb, ee),
                        ranks.bracket(aa, ee)-ranks.bracket(cc, dd),
                        ranks.bracket(dd, ee)]
    return coefficients(exterior)+[value for matrix in commutators for value in matrix]


def affine_conditions(kind, target):
    aa, bb, cc, dd, ee = target
    if kind == 'A':
        exterior = [wedge(aa, bb), wedge(aa, cc), wedge(bb, cc),
                    wedge(aa, ee), wedge(bb, dd)+wedge(cc, ee)]
        commutators = [ranks.bracket(aa, bb), ranks.bracket(aa, cc),
                       ranks.bracket(aa, ee)-ranks.bracket(cc, dd),
                       ranks.bracket(bb, dd), ranks.bracket(dd, ee)]
    else:
        assert kind == 'B'
        exterior = [wedge(aa-dd, bb), wedge(aa-dd, cc), wedge(bb, cc),
                    wedge(aa, ee), wedge(cc, ee)]
        commutators = [ranks.bracket(aa, cc),
                       ranks.bracket(aa, dd)+ranks.bracket(bb, cc),
                       ranks.bracket(bb, dd), ranks.bracket(cc, ee),
                       ranks.bracket(dd, ee)]
    return coefficients(exterior)+[value for matrix in commutators for value in matrix]


def full_jacobi_systems():
    variables = s.symbols('z:40')
    basis = matrix_basis()
    parameter_matrix = s.Matrix(5, 8, variables)
    target = [sum((parameter_matrix[i, j]*basis[j] for j in range(8)), s.zeros(3))
              for i in range(5)]
    data = [
        ('block point', (H, P, Q, U, V), block_conditions('point', target),
         [0, 0, b*b, -a*a, 0, a*b*b, -a**3, b**3, -a*a*b, a*b], 3, 7, 86),
        ('block line', (H, R, T, U, V), block_conditions('line', target),
         [b, -a, b*b, -a*a, 1, 0, a, -b, 0, a*b], 3, 6, 78),
        ('special affine point', (K, U, V, P, Q),
         special_affine_conditions('point', target),
         [b*b, a*a, -2*a*a*b, -2*a*b*b, a*b, -a*b*b, -b**3, a**3, a*a*b, 0],
         5, 7, 106),
        ('special affine line', (K, U, V, R, T),
         special_affine_conditions('line', target),
         [b*b, a*a, b, a, a*b, 0, b, -a, 0, 1], 5, 6, 98),
        ('affine A', (U, V, D2, R, T), affine_conditions('A', target),
         [a*b, b*b, 0, b, 0, -a, 0, -b, 0, 1], 5, 5, 90),
        ('affine B', (D1, U, V, D2, R), affine_conditions('B', target),
         [0, a*a, a*b, 0, a*b, b*b, 0, 0, -a, -b], 5, 5, 90),
    ]
    for name, source, expected, predicted_wedges, qrank, krank, rank in data:
        assert columns(source).rank() == 5
        fields = [ranks.field(value, a, b) for value in source]
        wedges = [s.expand(s.det(s.Matrix.hstack(fields[i], fields[j])))
                  for i, j in PAIRS]
        zero([found-wanted for found, wanted in zip(wedges, predicted_wedges)])
        assert exact_rank(coefficient_matrix(wedges, (a, b))[0]) == krank
        assert columns(brackets(source)).rank() == qrank
        actual = [value for expression in jacobi(
            ranks.pure_tensor(source, basis, parameter_matrix))
                  for value in s.Poly(expression, a, b, c, d).coeffs()]
        combined, _ = coefficient_matrix(actual+expected, variables)
        cut = len(actual)
        assert exact_rank(combined[:cut, :]) == rank
        assert exact_rank(combined[cut:, :]) == rank
        assert exact_rank(combined) == rank
        print(f'{name}: full40 Jacobi spans {rank}/{rank}/{rank}, '
              f'bracket/exterior ranks {qrank}/{krank} PASS', flush=True)


def collinear_support_hyperplanes():
    hp = (H, P, Q)
    xx, xy, xz, yy, yz, yw = s.symbols('xx xy xz yy yz yw')
    bx, by = xx*K+xy*U+xz*V, yy*K+yz*U+yw*V
    x, y = R+bx, T+by
    assert columns(brackets((*hp, bx))).rank() == 2
    assert columns([P, Q]+brackets((*hp, bx))).rank() == 2
    moving = brackets((*hp, x))
    assert columns(moving).rank() == 5
    five = [ranks.bracket(H, P), ranks.bracket(H, Q), ranks.bracket(H, x),
            ranks.bracket(P, x), ranks.bracket(Q, x)]
    assert s.expand(columns(five)[[1, 2, 3, 0, 5], :].det()) == 1
    eight = [ranks.bracket(H, P), ranks.bracket(H, Q), ranks.bracket(H, x),
             ranks.bracket(H, y), ranks.bracket(P, x), ranks.bracket(Q, y),
             ranks.bracket(P, y), ranks.bracket(Q, x)]
    assert s.expand(columns(eight).det()) == -1
    print('All source parameters: stabilizing hyperplane q2, moving '
          'hyperplane q5/minor1, two moving directions q8/minor-1 PASS')


def collinear_obstruction_and_lie_embeddings():
    basis = matrix_basis()
    centralizer_system = s.Matrix.vstack(*[
        s.Matrix.hstack(*(ranks.bracket(value, fixed).reshape(9, 1)
                          for value in basis)) for fixed in (H, P, Q)])
    assert exact_rank(centralizer_system) == 8
    # The only abelian standard two-dimensional radicals for the block sl2
    # are the pure row and pure column copies: the mixed graph has a nonzero
    # central bracket unless one graph coefficient is zero.
    lam, mu = s.symbols('lambda mu')
    first, second = lam*P+mu*T, lam*Q-mu*R
    zero(ranks.bracket(first, second)+3*lam*mu*H)
    zero(ranks.bracket(K, first)+first)
    zero(ranks.bracket(K, second)-second)
    zero(ranks.bracket(U, first)+second)
    zero(ranks.bracket(V, second)+first)
    print('Full centralizer of h_p is zero; the two actual special-affine '
          'radical embeddings and the mixed-graph obstruction PASS')


def main():
    full_jacobi_systems()
    collinear_support_hyperplanes()
    collinear_obstruction_and_lie_embeddings()
    print('PASS: six full40 exclusions and the general h_p-containing '
          'five-support reduction. Geometric exhaustion is proved in the manuscript.')


if __name__ == '__main__':
    main()
