"""Cartan-form proof of full mixed-rank-eight membership.

2026-12-10 / v0.63. Exact constant matrices verify the infinitesimal
Cartan stabilizer, the two complementary nilplane wedge spaces spanning
the bracket kernel, and the scalar quasicentroid. The manuscript supplies
the connected-component argument and global monopole/Casimir membership.
"""
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement

import sympy as s

import check_product as cp
import check_product_casimir_components as casimir
import check_product_puremixed_rankseven_cartan as cartan
import check_product_puremixed_rankthree as r
import check_product_puremixed_spectral_cubic as spectral
from check_product_puremixed_support_reduction import coefficient_matrix


def stabilizer_matrix():
    """Derivative of F -> F^*phi: row-major 8-by-8 endomorphisms."""
    def phi(i, j, k):
        return s.trace(cartan.BASIS[i]*r.bracket(cartan.BASIS[j],
                                                cartan.BASIS[k]))
    return s.Matrix([
        [int(b == i)*phi(a, j, k)+int(b == j)*phi(i, a, k)
         +int(b == k)*phi(i, j, a)
         for a in range(8) for b in range(8)]
        for i, j, k in cartan.TRIPLES])


def cartan_stabilizer(show=False):
    derivative = stabilizer_matrix()
    inner = s.Matrix.hstack(*(
        s.Matrix.hstack(*(cartan.coordinates(r.bracket(x, y))
                          for y in cartan.BASIS)).reshape(64, 1)
        for x in cartan.BASIS))
    assert derivative.shape == (56, 64) and inner.shape == (64, 8)
    assert derivative*inner == s.zeros(56, 8)
    assert cartan.rank(inner) == 8 and cartan.rank(derivative) == 56
    certificate = cp.rank_certificate(derivative.tolist())
    assert certificate[0] == 56 and certificate[3] == 95
    if show:
        print('Infinitesimal-stabilizer certificate '
              '(rank, rows, columns, minor mod101):', certificate)
    print('Cartan infinitesimal stabilizer exactly ad(sl3); '
          '56-by-64 derivative surjective, minor95 mod101: PASS')
    return derivative


def nilplane_wedges():
    """Column and row nilplanes, as two 28-by-10 coefficient matrices."""
    p = s.Matrix(s.symbols('p0:3'))
    u = p*s.Matrix([[-p[1], p[0], 0]])
    v = p*s.Matrix([[-p[2], 0, p[0]]])
    result = []
    for left, right in ((u, v), (u.T, v.T)):
        first, second = cartan.coordinates(left), cartan.coordinates(right)
        wedge = [s.cancel((first[i]*second[j]-first[j]*second[i])/p[0])
                 for i, j in cartan.PAIRS]
        matrix, _ = coefficient_matrix(wedge, list(p), cartan.MONOMIALS)
        result.append(matrix)
    return tuple(result)


def bracket_kernel_split(show=False):
    bracket = s.Matrix.hstack(*(
        cartan.coordinates(r.bracket(left, right))
        for left, right in combinations(cartan.BASIS, 2)))
    column_planes, row_planes = nilplane_wedges()
    joined = column_planes.row_join(row_planes)
    assert bracket.shape == (8, 28) and cartan.rank(bracket) == 8
    assert column_planes.shape == row_planes.shape == (28, 10)
    assert cartan.rank(column_planes) == cartan.rank(row_planes) == 10
    assert bracket*joined == s.zeros(8, 20)
    assert cartan.rank(joined) == 20
    certificate = cp.rank_certificate(joined.tolist())
    assert certificate[0] == 20 and certificate[3] == 8
    if show:
        print('Two-nilplane-spans certificate '
              '(rank, rows, columns, minor mod101):', certificate)
    print('Bracket kernel is the direct sum of column and row nilplane '
          'wedge spans (10+10), minor8 mod101: PASS')
    return bracket, column_planes, row_planes


def quasicentroid_matrix():
    """All [C X,Y]-[X,C Y]=0, including equal pairs X=Y."""
    bracket = {(i, j): cartan.coordinates(r.bracket(cartan.BASIS[i],
                                                  cartan.BASIS[j]))
               for i in range(8) for j in range(8)}
    pairs = list(combinations_with_replacement(range(8), 2))
    result = s.zeros(8*len(pairs), 64)
    for row, (i, j) in enumerate(pairs):
        for h in range(8):
            result[8*row:8*row+8, 8*h+i] += bracket[h, j]
            result[8*row:8*row+8, 8*h+j] -= bracket[i, h]
    return result


def quasicentroid(show=False):
    matrix = quasicentroid_matrix()
    identity = s.eye(8).reshape(64, 1)
    assert matrix.shape == (288, 64)
    assert matrix*identity == s.zeros(288, 1)
    assert cartan.rank(matrix) == 63
    certificate = cp.rank_certificate(matrix.tolist())
    assert certificate[0] == 63 and certificate[3] == 43
    if show:
        print('Quasicentroid certificate '
              '(rank, rows, columns, minor mod101):', certificate)
    print('Quasicentroid consists exactly of scalars: '
          '288-by-64 system rank63, minor43 mod101: PASS')
    return matrix


def two_casimir_types(show=False):
    same = casimir.standard_same_family()[0]
    dual = casimir.standard_dual_family()[0]
    same_coefficients = spectral.mixed_matrix(same)
    dual_coefficients = spectral.mixed_matrix(dual)
    assert not cp.jacobi(same) and not cp.jacobi(dual)
    for matrix in spectral.BASIS:
        assert spectral.action(same_coefficients.T, matrix) == matrix
        assert spectral.action(dual_coefficients.T, matrix) == matrix.T
    jacobian = s.Matrix(cp.derivative_matrix(dual))[:, 10:74]
    assert jacobian.shape == (160, 64) and cartan.rank(jacobian) == 55
    certificate = cp.rank_certificate(jacobian.tolist())
    assert certificate[0] == 55 and certificate[3] == 100
    if show:
        print('Dual-Casimir pure-Jacobi certificate '
              '(rank, rows, columns, minor mod101):', certificate)
    print('Identity and matrix transpose are the two Casimir types; '
          'dual pure-Jacobi rank55 and tangent dimension9: PASS')


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    arguments = parser.parse_args()
    cartan_stabilizer(arguments.certificates)
    bracket_kernel_split(arguments.certificates)
    quasicentroid(arguments.certificates)
    two_casimir_types(arguments.certificates)
    print('PASS: constant algebra certificates for full rank-eight '
          'membership. The two-component argument and global conclusion '
          'are proved in the manuscript, not inferred from samples.')


if __name__ == '__main__':
    main()
