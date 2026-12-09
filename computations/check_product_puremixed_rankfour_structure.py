"""Exact finite algebra for the general mixed-rank-four support reduction.

2026-12-10 / v0.59.  The manuscript proves the exhaustion of arbitrary
four-planes, the evaluation-kernel geometry, and the divisibility of bundle
sections.  This checker verifies the finite matrix normal forms and symbolic
identities used in those proofs.  It does not infer exhaustion from sampling,
classify all Poisson completions, or constitute a formal proof.
"""
from itertools import combinations

import sympy as s

import check_product_puremixed_rankthree as ranks
import check_product_puremixed_support_reduction as supports


PAIRS = tuple(combinations(range(4), 2))
E = ranks.elementary
bracket = ranks.bracket
BASIS = supports.matrix_basis()
KLEIN = s.zeros(6)
for i, j, value in [(0, 5, 1), (1, 4, -1), (2, 3, 1)]:
    KLEIN[i, j] = KLEIN[j, i] = value


def traceless(matrix):
    return matrix-s.trace(matrix)*s.eye(3)/3


def columns(matrices):
    return s.Matrix.hstack(*(m.reshape(9, 1) for m in matrices))


def span_rank(matrices):
    return columns(matrices).rank() if matrices else 0


def bracket_matrix(matrices):
    return columns([bracket(left, right)
                    for left, right in combinations(matrices, 2)])


def centralizer(matrices):
    equations = s.Matrix.vstack(*[
        columns([bracket(basis, matrix) for basis in BASIS])
        for matrix in matrices])
    return [sum((coefficient*basis for coefficient, basis
                 in zip(vector, BASIS)), s.zeros(3))
            for vector in equations.nullspace()]


def center_dimension(matrices):
    equations = s.Matrix.vstack(*[
        columns([bracket(basis, matrix) for basis in matrices])
        for matrix in matrices])
    return len(equations.nullspace())


def wedge_matrix(matrices):
    c, d = s.symbols('c d')
    fields = [ranks.field(matrix, c, d) for matrix in matrices]
    polynomials = [s.Poly(s.det(s.Matrix.hstack(fields[i], fields[j])), c, d)
                   for i, j in PAIRS]
    monomials = sorted(set().union(*(set(p.monoms()) for p in polynomials)))
    return s.Matrix([[p.coeff_monomial(mon) for p in polynomials]
                     for mon in monomials])


def zero(matrix):
    assert all(s.expand(entry) == 0 for entry in matrix), matrix


def centralizer_normal_forms():
    for nonregular in [s.diag(1, 1, -2), E(0, 1)]:
        algebra = centralizer([nonregular])
        assert len(algebra) == 4
        assert bracket_matrix(algebra).rank() == 3
    for plane in [[E(0, 1), E(0, 2)], [E(0, 1), E(2, 1)]]:
        algebra = centralizer(plane)
        assert len(algebra) == 2
        assert span_rank(algebra+plane) == 2
        zero(bracket(*plane))
    common_image = [traceless(E(0, 0)), E(0, 1), E(0, 2)]
    assert len(centralizer(common_image)) == 0
    assert len(centralizer([matrix.T for matrix in common_image])) == 0
    print('Nonregular centralizers, minimal-nilpotent abelian planes, '
          'and maximal common-image/kernel spaces: PASS')


def compression_normal_forms():
    forms = {
        'pairing rank one': [E(0, 1), E(0, 2),
                             traceless(E(1, 1)), E(1, 2)],
        'pairing rank two': [traceless(E(0, 0)), E(0, 1),
                             E(1, 0), traceless(E(1, 1))],
    }
    for name, matrices in forms.items():
        derived = bracket_matrix(matrices)
        omega = wedge_matrix(matrices)
        assert span_rank(matrices) == 4
        assert derived.rank() == 3
        assert columns(matrices).row_join(derived).rank() == 4
        assert center_dimension(matrices) == 1
        assert omega.rank() == 3
        bracket_dual = s.Matrix.hstack(*(row.T for row in derived.rowspace()))
        wedge_kernel = s.Matrix.hstack(*omega.nullspace())
        zero(bracket_dual.T*KLEIN*bracket_dual)
        assert (wedge_kernel.T*KLEIN*wedge_kernel).rank() == 3
        print(f'Compression {name}: Lie, center 1, derived 3, exterior 3, '
              'isotropic bracket-dual image and nondegenerate wedge kernel: PASS')


def common_image_extension():
    hp = [traceless(E(0, 0)), E(0, 1), E(0, 2)]
    nilradical = [E(0, 1), E(0, 2)]
    assert bracket_matrix(hp).rank() == 2
    assert columns(nilradical).row_join(bracket_matrix(hp)).rank() == 2
    x = s.symbols('x0:6')
    stable = s.Matrix([[x[0], x[1], x[2]],
                       [0, x[3], x[4]], [0, x[5], -x[0]-x[3]]])
    for matrix in hp:
        commutator = bracket(stable, matrix)
        commutator[0, 1] = commutator[0, 2] = 0
        zero(commutator)
    unstable = s.Matrix([[x[0], x[1], x[2]],
                         [1, x[3], x[4]], [0, x[5], -x[0]-x[3]]])
    generators = nilradical+[bracket(unstable, matrix) for matrix in hp]
    minor = columns(generators).extract([1, 2, 3, 4, 5], range(5))
    assert s.expand(minor.det()) == 1
    print('Common-image three-space: all stabilizing brackets in its '
          'two-plane nilradical; nonstabilizing extension has a constant '
          'five-by-five minor equal to 1: PASS')


def alternating_matrix(coordinates):
    result = s.zeros(4)
    for value, (i, j) in zip(coordinates, PAIRS):
        result[i, j], result[j, i] = value, -value
    return result


def klein_pencils():
    standard = s.eye(6)
    pencils = [
        (0, s.Matrix.hstack(standard[:, 0], standard[:, 1])),
        (1, s.Matrix.hstack(standard[:, 0], standard[:, 1]+standard[:, 4])),
        (2, s.Matrix.hstack(standard[:, 0], standard[:, 5])),
    ]
    for expected, pencil in pencils:
        assert (pencil.T*KLEIN*pencil).rank() == expected
        common_radical = s.Matrix.vstack(
            *(alternating_matrix(pencil[:, i]) for i in range(2)))
        assert len(common_radical.nullspace()) == (1 if expected == 0 else 0)
    u, v = s.symbols('u v')
    d1 = s.Matrix([[u, 0], [v, 0]])
    d2 = s.Matrix([[0, u], [0, v]])
    zero(bracket(d1, d2)-u*d2+v*d1)
    print('Klein pencil ranks 0, 1, 2 and the rank-one-pencil '
          'Jacobi identity on the abelian two-plane: PASS')


def conic_and_exterior_power():
    u, v = s.symbols('u v')
    graph = s.Matrix([[u, 0], [0, u], [v, 0], [0, v]])
    plucker = s.Matrix([graph.extract(pair, (0, 1)).det() for pair in PAIRS])
    assert plucker == s.Matrix([u**2, 0, u*v, -u*v, 0, v**2])
    zero(plucker.T*KLEIN*plucker)
    plane = s.Matrix([[s.Poly(entry, u, v).coeff_monomial(monomial)
                       for monomial in (u**2, u*v, v**2)] for entry in plucker])
    assert (plane.T*KLEIN*plane).rank() == 3

    coefficients = s.symbols('f0:16')
    linear = s.Matrix(4, 4, coefficients)
    exterior = s.Matrix([[linear.extract(rows, cols).det() for cols in PAIRS]
                         for rows in PAIRS])
    zero(exterior.T*KLEIN*exterior-s.expand(linear.det())*KLEIN)
    print('Smooth conic graph normal form and the full symbolic identity '
          '(exterior^2 F)^t J (exterior^2 F) = det(F) J: PASS')


def main():
    centralizer_normal_forms()
    compression_normal_forms()
    common_image_extension()
    klein_pencils()
    conic_and_exterior_power()
    print('General mixed-rank-four support reduction: finite algebra PASS; '
          'geometric exhaustion is proved in the manuscript.')


if __name__ == '__main__':
    main()
