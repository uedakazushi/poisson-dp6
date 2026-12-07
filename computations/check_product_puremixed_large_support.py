"""Large pure-mixed supports: exact normal-form and exclusion certificates.

2026-12-08 / v0.44.  All ranks are over QQ.  The manuscript supplies the
hyperplane-bracket inequality and the exhaustive centralizer-orbit argument.
This script checks every displayed support, every five-dimensional witness,
and the symbolic unipotent normalization.  It does not classify supports
whose bracket span is all of sl(3), or all tensors with maximal-parabolic
support.
"""
from itertools import combinations

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as cp
from check_product_puremixed_rankthree import elementary as E


D = s.diag(1, -1, 0)
Z = s.diag(1, 1, -2)
ZS = [D, Z, E(0, 1), E(1, 0)]
ZN = [Z, E(0, 1), E(0, 2), E(2, 1)]
EP, EQ, FP, FQ = E(0, 2), E(1, 2), E(2, 0), E(2, 1)


def bracket(x, y):
    return x*y-y*x


def span(matrices):
    return s.Matrix.hstack(*(matrix.reshape(9, 1) for matrix in matrices))


def rank(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank()


def bracket_span(basis):
    return span([bracket(x, y) for x, y in combinations(basis, 2)])


def wedge_rank(basis):
    x0, x1, x2 = s.symbols('x0 x1 x2')
    x = s.Matrix([x0, x1, x2])
    polys = [s.Poly(s.det(s.Matrix.hstack(x, a*x, b*x)), x0, x1, x2)
             for a, b in combinations(basis, 2)]
    monomials = [(i, j, 3-i-j) for i in range(4) for j in range(4-i)]
    return rank(s.Matrix([[p.coeff_monomial(m) for p in polys]
                          for m in monomials]))


def support_table():
    """name, full support basis, omega rank, witness equation, [H,H] basis."""
    return [
        ('s1', ZS+[EP, FQ], 8, [0, 0, 0, 1, 0, 0],
         [E(0, 1), EP, FQ]),
        ('s2', ZS+[EP+FP, EQ], 9, [0, 0, 1, 0, 0, 0],
         [E(1, 0), EP-FP, EQ]),
        ('s3', ZS+[EP+FP, FQ], 8, [0, 0, 0, 1, 0, 0],
         [E(0, 1), EP-FP, FQ]),
        ('s4', ZS+[EP+FP, EQ+FQ], 10, [0, 0, -1, 1, 0, 0],
         [E(0, 1)-E(1, 0), EP-FP, EQ-FQ]),
        ('n1', ZN+[D, EQ+FP], 8, [0, 0, 0, 0, 0, 1],
         [E(0, 1), EP, FQ]),
        ('n2', ZN+[E(1, 0), EQ], 8, [0, 0, 0, 1, 0, 0],
         [D, EP, EQ]),
        ('n3', ZN+[E(1, 0), FP], 9, [0, 0, 1, 0, 0, 0],
         [D, FQ, FP]),
        ('n4', ZN+[E(1, 0), EQ+FP], 10, [0, 0, -1, 1, 0, 0],
         [D, EP-FQ, EQ-FP]),
    ]


def check_supports():
    parabolics = [('line', ZS+[EP, EQ], 6),
                  ('point', ZS+[FP, FQ], 7)]
    for name, basis, wrank in parabolics:
        assert rank(span(basis)) == 6
        assert rank(bracket_span(basis)) == 5
        assert wedge_rank(basis) == wrank
        print('parabolic', name, ': dim S / [S,S] / omega = 6 / 5 /', wrank)

    for name, basis, wrank, equation, expected in support_table():
        assert rank(span(basis)) == 6
        assert rank(bracket_span(basis)) == 7
        assert wedge_rank(basis) == wrank
        normal = Z if name.startswith('s') else E(0, 1)
        assert all(s.trace(normal*bracket(x, y)) == 0
                   for x, y in combinations(basis, 2))
        hyperplane = [sum((co*x for co, x in zip(v, basis)), s.zeros(3))
                      for v in s.Matrix([equation]).nullspace()]
        assert rank(span(hyperplane)) == 5
        actual = bracket_span(hyperplane)
        assert rank(actual) == rank(span(expected)) == 3
        assert rank(actual.row_join(span(expected))) == 3
        print(name, ': dim[S,S]=7, omega=', wrank,
              ', dim H=5, explicit [H,H] dimension=3: PASS', sep='')

    # The first two nilpotent normal forms are the two maximal parabolics.
    nil_point = ZN+[D, EQ]
    nil_line = ZN+[D, FP]
    for basis, vector in [(nil_point, s.eye(3)[:, 0])]:
        assert all(rank(s.Matrix.hstack(vector, x*vector)) == 1 for x in basis)
        assert rank(span(basis)) == 6 and rank(bracket_span(basis)) == 5
    covector = s.Matrix([[0, 1, 0]])
    assert all(rank(s.Matrix.vstack(covector, covector*x)) == 1 for x in nil_line)
    assert rank(span(nil_line)) == 6 and rank(bracket_span(nil_line)) == 5


def check_nilpotent_normalization():
    u, v, w = s.symbols('u v w')
    g = (s.eye(3)+w*E(0, 1))*(s.eye(3)+u*EP)*(s.eye(3)+v*FQ)
    assert g.det() == 1 and bracket(g, E(0, 1)) == s.zeros(3)
    expected = E(1, 0)+(w+u*v/2)*D-u*EQ+v*FP
    remainder = (g*E(1, 0)*g.inv()-expected).applyfunc(s.expand)
    assert bracket(E(0, 1), remainder) == s.zeros(3)
    assert s.trace(remainder) == 0
    # The quotient coordinate on E10 is one; the other three are arbitrary.
    aa, bb, cc = s.symbols('a b c')
    assert expected.subs({u: -bb, v: cc, w: aa+bb*cc/2}) == (
        E(1, 0)+aa*D+bb*EQ+cc*FP)
    print('Nilpotent quotient: all three affine coordinates normalized '
          'by the exact centralizer action: PASS')


def check_rank_seven_obstruction():
    # E01-perp is the hyperplane X10=0.  It contains the stabilizer of e0.
    g_basis = ZS+[EP, EQ, FP, FQ]
    s7 = [x for x in g_basis if x != E(1, 0)]
    p6 = ZN+[D, EQ]
    assert rank(span(s7)) == 7 and rank(bracket_span(s7)) == 8
    assert rank(span(s7).row_join(span(p6))) == 7
    assert rank(bracket_span(p6)) == 5
    assert all(s.trace(E(0, 1)*x) == 0 for x in s7)
    print('Minimal-nilpotent-normal hyperplane: bracket drop 8-5=3 > 2: PASS')

    # A known mixed-seven example remains allowed by the new obstruction.
    family = cp.monopole_family()
    point = cp.sum_objects([(1, family[0]), (1, family[3])])
    coordinates = cp.coordinates(point)
    assert not any(coordinates[:10]+coordinates[74:])
    assert not cp.jacobi(point)
    mixed = s.Matrix(8, 8, coordinates[10:74])
    assert rank(mixed) == 7
    matrices = [E(1, 1)-s.eye(3)/3, E(2, 2)-s.eye(3)/3,
                E(1, 0), E(2, 0), E(1, 2), E(2, 1), -E(0, 1), -E(0, 2)]
    gram = s.Matrix([[s.trace(x*y) for y in matrices] for x in matrices])
    for tensor in (mixed, mixed.T):
        kernel = (tensor.T*gram).nullspace()
        assert len(kernel) == 1
        normal = sum((co*x for co, x in zip(kernel[0], matrices)), s.zeros(3))
        assert normal**3 == -s.eye(3) and normal**2 != s.zeros(3)
    print('Known monopole mixed-seven point: both normals satisfy Z^3=-I, '
          'and neither is minimal nilpotent: PASS')


def main():
    check_supports()
    check_nilpotent_normalization()
    check_rank_seven_obstruction()


if __name__ == '__main__':
    main()
