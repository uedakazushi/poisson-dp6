"""General pure-mixed support constraints and intermediate mixed ranks.

2026-12-07 / v0.39.  The manuscript proves the dimension statements for
arbitrary supports.  This checks the full one-sided affine Jacobi system,
the known monopole component inside the fixed-pure scheme, and universal
families realizing mixed ranks five, six and seven.  It is not an exhaustive
classification of all supports of those dimensions.
"""
from argparse import ArgumentParser
from itertools import combinations

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as e
import check_product_casimir_components as casimir
import check_product_puremixed_rankthree as ranks
import check_product_puremixed_ss as ss


def exact_rank(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank()


def matrix_basis():
    return [s.diag(1, -1, 0), s.diag(0, 1, -1)]+[
        ranks.elementary(i, j) for i in range(3) for j in range(3) if i != j]


def coefficient_matrix(expressions, variables, monomials=None):
    polynomials = [s.Poly(s.expand(f), *variables) for f in expressions]
    if monomials is None:
        monomials = sorted(set().union(*(set(f.monoms()) for f in polynomials)))
    return s.Matrix([[f.coeff_monomial(m) for m in monomials]
                     for f in polynomials]), monomials


def one_sided_affine():
    """Retain all 32 coefficients on the unrestricted second support."""
    a, b, c, d = ranks.COORDS
    H = s.diag(-s.Rational(1, 3), s.Rational(2, 3), -s.Rational(1, 3))
    P = ranks.elementary(1, 2)
    K = s.diag(-s.Rational(2, 3), s.Rational(1, 3), s.Rational(1, 3))
    Q = -ranks.elementary(0, 2)
    left = [H, P, K, Q]
    basis = matrix_basis()
    variables = s.symbols('r:32')
    coefficients = s.Matrix(4, 8, variables)
    Ys = [sum((coefficients[i, j]*basis[j] for j in range(8)), s.zeros(3))
          for i in range(4)]
    tensor = ranks.pure_tensor(left, basis, coefficients)
    jacobi = []
    for entry in ss.jacobi(tensor):
        jacobi.extend(s.Poly(entry, a, b, c, d).coeffs())
    expected = []
    fields = [ranks.field(Y, c, d) for Y in Ys]
    for i, j in [(0, 1), (2, 3)]:
        expected.extend(s.Poly(s.det(s.Matrix.hstack(fields[i], fields[j])),
                               c, d).coeffs())
    for i, j in [(0, 2), (0, 3), (1, 2), (1, 3)]:
        expected.extend(ranks.bracket(Ys[i], Ys[j]))
    combined, monomials = coefficient_matrix(jacobi+expected, variables)
    lhs = combined[:len(jacobi), :]
    rhs = combined[len(jacobi):, :]
    assert exact_rank(lhs) == exact_rank(rhs) == exact_rank(combined)

    # For distinct image points p=e_1 and q=e_0, the common-image models
    # commute precisely when the two covector spaces annihilate q and p.
    alpha = s.Matrix(1, 3, s.symbols('a0:3'))
    beta = s.Matrix(1, 3, s.symbols('b0:3'))
    p, q = s.eye(3)[:, 1], s.eye(3)[:, 0]
    expected_bracket = p*(alpha*q)[0]*beta-q*(beta*p)[0]*alpha
    assert ranks.bracket(p*alpha, q*beta) == expected_bracket
    assert ranks.bracket(p*alpha, q*beta).subs(
        {alpha[0, 0]: 0, beta[0, 1]: 0}) == s.zeros(3)
    print('One-sided embedded aff(1)^2: all 32 target coefficients, '
          'full Jacobi ideal, collinear pairs and cross-commutation: PASS')


def kirillov_normal_forms():
    basis = matrix_basis()
    for Z in [s.diag(1, 1, -2), ranks.elementary(0, 1)]:
        adjoint = s.Matrix.hstack(*[s.Matrix(ranks.bracket(Z, X)).reshape(9, 1)
                                   for X in basis])
        omega = s.Matrix([[s.trace(Z*ranks.bracket(X, Y))
                           for Y in basis] for X in basis])
        assert exact_rank(adjoint) == exact_rank(omega) == 4
        assert omega+omega.T == s.zeros(8)
        for kernel in adjoint.nullspace():
            assert omega*kernel == s.zeros(8, 1)
    print('Two nonregular Kirillov normal forms: centralizer dimension four, '
          'alternating rank four and common radical: PASS')


def monopole_fixed_pure(show=False):
    family = e.monopole_family()
    for point in family:
        coordinates = e.coordinates(point)
        assert not any(coordinates[:10]+coordinates[74:])
        assert not e.jacobi(point)
    for i, j in combinations(range(4), 2):
        assert not e.jacobi_derivative(family[i], family[j])
    point = family[0]
    J = s.Matrix(e.derivative_matrix(point))[:, 10:74]
    full_D = s.Matrix(e.parameter_matrix(point, family))
    assert full_D[:10, :] == s.zeros(10, full_D.cols)
    assert full_D[74:, :] == s.zeros(10, full_D.cols)
    D = full_D[10:74, :]
    assert J*D == s.zeros(160, D.cols)
    for name, matrix, rank, minor in [('J0', J, 45, 82), ('D0', D, 19, 95)]:
        assert exact_rank(matrix) == rank
        certificate = e.rank_certificate(matrix.tolist())
        assert certificate[0] == rank and certificate[3] == minor
        if show:
            print('Monopole fixed-pure', name, certificate)
    h, x, y, z = s.symbols('h x y z')
    mixed = sum((s.Matrix(8, 8, e.coordinates(p)[10:74])*v
                 for p, v in zip(family, (h, x, y, z))), s.zeros(8))
    assert s.factor(mixed.det()) == h**5*(h*y*y+x*z*z)
    for weights, rank in [([1, 0, 0, 0], 6), ([1, 0, 0, 1], 7),
                          ([1, 0, 1, 0], 8)]:
        member = e.sum_objects(zip(weights, family))
        assert s.Matrix(8, 8, e.coordinates(member)[10:74]).rank() == rank
        assert casimir.pfaffian(member)
    # At the original mixed-six point, the left support is the affine
    # Lie algebra, while the displayed right support is not Lie closed.
    a, b, c, d = ranks.COORDS
    radial = s.Matrix([c, d])
    right = [s.Matrix([0, c]), d*radial, s.Matrix([d, 1]),
             s.Matrix([1, 0]), c*radial, radial]
    M = s.Matrix(8, 8, e.coordinates(point)[10:74])
    assert M[:6, :].rank() == 6 and M[6:, :] == s.zeros(2, 8)
    rows = s.zeros(6, 8)
    for i, entries in enumerate([{5: 1}, {7: 1}, {3: 1, 4: 1},
                                 {2: 1}, {6: 1}, {0: 1, 1: 1}]):
        for j, value in entries.items():
            rows[i, j] = value
    assert M.col_join(rows).rank() == rows.rank() == 6
    monomials = [1, c, d, c*c, c*d, d*d]
    vector = lambda field: s.Matrix([s.Poly(v, c, d).coeff_monomial(m)
                                    for v in field for m in monomials])
    columns = s.Matrix.hstack(*[vector(field) for field in right])
    assert columns.rank() == 6
    outside = s.Matrix([2*c, d])
    assert columns.row_join(vector(outside)).rank() == 7
    print('Known monopole component in P0: universal pure zero, QQ45/19, '
          'JD=0, minors82/95, determinant and rational mixed6/7/8 points: PASS')


def intermediate_ranks():
    same, r, h = casimir.standard_same_family()
    q = e.sum_objects([(1, r), (-1, h)])
    for point in (same, q):
        coordinates = e.coordinates(point)
        assert not any(coordinates[:10]+coordinates[74:])
        assert not e.jacobi(point)
    assert not e.jacobi_derivative(same, q)
    t, u = s.symbols('t u')
    mixed = (t*s.Matrix(8, 8, e.coordinates(same)[10:74])
             +u*s.Matrix(8, 8, e.coordinates(q)[10:74]))
    cartan = s.Matrix([[2*t, t-u], [t+u, 2*t]])
    assert mixed[:2, :2] == cartan
    assert cartan.det() == 3*t*t+u*u
    assert s.factor(mixed.det()) == -(t-u)**3*(t+u)**3*(3*t*t+u*u)
    # The remaining six rows/columns form a weighted permutation matrix.
    root = mixed[2:, 2:]
    assert all(sum(entry != 0 for entry in root.row(i)) == 1 for i in range(6))
    assert s.factor(root.det()) == -(t-u)**3*(t+u)**3
    for sign in (-1, 1):
        assert mixed.subs({t: 1, u: sign}).rank() == 5
    algebraic = mixed.subs({t: 1, u: s.sqrt(3)*s.I})
    assert algebraic.rank() == 7
    # These identities are degree two, so a 3x3 integral grid is unisolvent.
    for tv in range(3):
        for uv in range(3):
            point = e.sum_objects([(tv, same), (uv, q)])
            assert casimir.pfaffian(point) == casimir.expected_same_pfaffian(tv, uv, -uv)
    rankfive = e.sum_objects([(1, same), (1, q)])
    assert casimir.pfaffian(rankfive)
    print('Pure same-Casimir pencil: universal Jacobi/Pfaffian, exact '
          'determinant, complete mixed-rank 0/5/7/8 strata: PASS')


def main(show=False):
    one_sided_affine()
    kirillov_normal_forms()
    monopole_fixed_pure(show)
    intermediate_ranks()


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
