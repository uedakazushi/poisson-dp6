"""Finite matrix algebra for five-planes with three-dimensional bracket image.

2026-12-10 / v0.60.  The manuscript proves the classification of arbitrary
five-planes with q=3 and the nonexistence of q=4.  This checker verifies the
four normal forms, their exterior ranks and the Jordan associator identity.
It does not replace the geometric exhaustion or the Cartan-three-form proof.
The unrestricted target-Jacobi exclusions are checked in five_exclusions.
"""
from itertools import combinations

import sympy as s

import check_product_puremixed_rankthree as ranks
from check_product_puremixed_support_reduction import (
    coefficient_matrix, exact_rank)


E = ranks.elementary
H = s.diag(s.Rational(2, 3), -s.Rational(1, 3), -s.Rational(1, 3))
D0, D1 = s.diag(1, -1, 0), s.diag(0, 1, -1)
PAIRS = tuple(combinations(range(5), 2))
NORMAL_FORMS = {
    'borel': [D0, D1, E(0, 1), E(1, 2), E(0, 2)],
    'point': [H, E(0, 1), E(0, 2), E(1, 2), E(2, 1)],
    'line': [H, E(1, 0), E(2, 0), E(1, 2), E(2, 1)],
    'symmetric': [D0, D1, E(0, 1)+E(1, 0),
                  E(0, 2)+E(2, 0), E(1, 2)+E(2, 1)],
}
EXPECTED = {'borel': (5, 5, 3), 'point': (7, 6, 2),
            'line': (6, 6, 2), 'symmetric': (10, 8, 0)}


def zero(matrix):
    assert all(s.expand(entry) == 0 for entry in matrix), matrix


def columns(matrices):
    return s.Matrix.hstack(*(matrix.reshape(9, 1) for matrix in matrices))


def traceless(matrix):
    return matrix-s.trace(matrix)*s.eye(3)/3


def jordan(left, right):
    return (left*right+right*left)/2


def exterior_matrix(matrices):
    a, b = s.symbols('a b')
    fields = [ranks.field(matrix, a, b) for matrix in matrices]
    wedges = [s.expand(s.det(s.Matrix.hstack(fields[i], fields[j])))
              for i, j in PAIRS]
    coefficients, monomials = coefficient_matrix(wedges, (a, b))
    return coefficients, wedges, monomials


def normal_form_invariants():
    for name, support in NORMAL_FORMS.items():
        source = columns(support)
        brackets = [ranks.bracket(left, right)
                    for left, right in combinations(support, 2)]
        image = columns(brackets)
        derived = [vector.reshape(3, 3) for vector in image.columnspace()]
        exterior, _, _ = exterior_matrix(support)
        k, generated, intersection = EXPECTED[name]
        assert exact_rank(source) == 5
        assert exact_rank(image) == 3
        assert exact_rank(exterior) == k
        assert exact_rank(source.row_join(image)) == generated
        assert 5+3-generated == intersection
        jordan_products = [traceless(jordan(left, right))
                           for left in support for right in support]
        assert exact_rank(source.row_join(columns(jordan_products))) == 5
        derived_source = [ranks.bracket(left, right)
                          for left in derived for right in support]
        assert exact_rank(source.row_join(columns(derived_source))) == 5
        derived_derived = [ranks.bracket(left, right)
                           for left, right in combinations(derived, 2)]
        assert exact_rank(image.row_join(columns(derived_derived))) == 3
        print(f'{name}: q=3, k={k}, dim(S+[S,S])={generated}, '
              f'dim(S intersect [S,S])={intersection}, '
              'Jordan closure and symmetric-pair bracket identities: PASS')


def exterior_certificates():
    a, b = s.symbols('a b')
    expected_wedges = {
        'point': [0, 0, b*b, -a*a, 0, a*b*b, -a**3,
                  b**3, -a*a*b, a*b],
        'line': [b, -a, b*b, -a*a, 1, 0, a, -b, 0, a*b],
    }
    for name, expected in expected_wedges.items():
        _, actual, _ = exterior_matrix(NORMAL_FORMS[name])
        zero(s.Matrix(actual)-s.Matrix(expected))
    symmetric, _, monomials = exterior_matrix(NORMAL_FORMS['symmetric'])
    assert len(monomials) == 10 and symmetric.shape == (10, 10)
    determinant = symmetric.det()
    assert determinant != 0 and determinant.is_Rational
    print('All point/line exterior monomials: PASS; '
          f'symmetric ten-by-ten exterior determinant = {determinant}')


def universal_jordan_identity():
    x = s.Matrix(3, 3, s.symbols('x0:9'))
    y = s.Matrix(3, 3, s.symbols('y0:9'))
    z = s.Matrix(3, 3, s.symbols('z0:9'))
    zero(ranks.bracket(ranks.bracket(x, y), z)
         - 4*(jordan(x, jordan(y, z))-jordan(y, jordan(x, z))))
    cartan = s.trace(x*ranks.bracket(y, z))
    assert s.expand(cartan-s.trace(y*ranks.bracket(z, x))) == 0
    assert s.expand(cartan+s.trace(y*ranks.bracket(x, z))) == 0
    print('Universal Jordan associator and alternating Cartan three-form '
          'identities, with all 27 matrix entries retained: PASS')


def main():
    normal_form_invariants()
    exterior_certificates()
    universal_jordan_identity()
    print('Five-plane small-bracket finite algebra: PASS; '
          'arbitrary-space exhaustion and q=4 exclusion are proved in text.')


if __name__ == '__main__':
    main()
