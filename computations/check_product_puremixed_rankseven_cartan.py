"""Cartan three-forms force a unique projective normal for mixed rank seven.

2026-12-10 / v0.62.  Reconstructs the complete constant 80-by-56 system,
its 11-dimensional kernel, all semisimple parameters, and every remaining
Jordan stratum.  The passage from one Jacobi half to the radical of a
pulled-back Cartan form is proved in the manuscript, not inferred from
samples.  Uses the existing sl3 basis and exact coefficient helpers.
"""
from argparse import ArgumentParser
from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as cp
import check_product_puremixed_rankthree as r
from check_product_puremixed_support_reduction import (
    coefficient_matrix, matrix_basis)

BASIS = matrix_basis()
PAIRS = list(combinations(range(8), 2))
TRIPLES = list(combinations(range(8), 3))
MONOMIALS = [m for m in product(range(4), repeat=3) if sum(m) == 3]
COLUMNS = s.Matrix.hstack(*(m.reshape(9, 1) for m in BASIS))
E = r.elementary


def rank(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank()


def coordinates(matrix):
    return COLUMNS.gauss_jordan_solve(matrix.reshape(9, 1))[0]


def contraction(matrix):
    """The matrix of i_matrix on alternating three-forms, in fixed bases."""
    coefficients = coordinates(matrix)
    result = s.zeros(28, 56)
    for column, indices in enumerate(TRIPLES):
        for place, index in enumerate(indices):
            pair = tuple(k for k in indices if k != index)
            result[PAIRS.index(pair), column] += (-1)**place*coefficients[index]
    return result


def radical_matrix(threeform):
    return s.Matrix.hstack(*(contraction(x)*threeform for x in BASIS))


def threeform_space(show=False):
    p = s.Matrix(s.symbols('p0:3'))
    u = coordinates(p*s.Matrix([[-p[1], p[0], 0]]))
    v = coordinates(p*s.Matrix([[-p[2], 0, p[0]]]))
    # u wedge v is divisible by p0; its quotient has degree three and
    # spans wedge^2(n_p) on the dense chart p0 != 0.
    wedge = [s.cancel((u[i]*v[j]-u[j]*v[i])/p[0]) for i, j in PAIRS]
    coefficients, _ = coefficient_matrix(wedge, list(p), MONOMIALS)
    assert coefficients.shape == (28, 10) and rank(coefficients) == 10
    blocks = []
    for k in range(8):
        block = s.zeros(56, 10)
        for row, (i, j) in enumerate(PAIRS):
            if k in (i, j):
                continue
            indices = [i, j, k]
            sign = (-1)**sum(indices[a] > indices[b]
                             for a in range(3) for b in range(a+1, 3))
            block[TRIPLES.index(tuple(sorted(indices))), :] += (
                sign*coefficients[row, :])
        blocks.append(block)
    constraints = s.Matrix.hstack(*blocks).T
    phi = s.Matrix([s.trace(BASIS[i]*r.bracket(BASIS[j], BASIS[k]))
                    for i, j, k in TRIPLES])
    determinants = [s.det(s.Matrix.hstack(BASIS[i]*p, BASIS[j]*p, BASIS[k]*p))
                    for i, j, k in TRIPLES]
    psi, _ = coefficient_matrix(determinants, list(p), MONOMIALS)
    forms = phi.row_join(psi)
    assert constraints.shape == (80, 56)
    assert constraints*forms == s.zeros(80, 11)
    assert rank(forms) == 11 and rank(constraints) == 45
    certificate = cp.rank_certificate(constraints.tolist())
    assert certificate[0] == 45 and certificate[3] == 100
    if show:
        print('80-by-56 kernel certificate (rank, rows, columns, minor mod101):',
              certificate)
    print('All collinear nilpotent planes: rank45 constraints, '
          '11 independent forms phi plus ten determinant coefficients: PASS')
    return forms


def diagonal_parameters(forms):
    a, b = s.symbols('a b')
    parameter = s.symbols('c ' + ' '.join('f'+''.join(map(str, m))
                                        for m in MONOMIALS))
    c = parameter[0]
    f = dict(zip(MONOMIALS, parameter[1:]))
    equations = contraction(s.diag(a, b, -a-b))*forms*s.Matrix(parameter)
    expected = {}
    for pair, mon in [((0, 2), (0, 2, 1)), ((0, 3), (0, 1, 2)),
                      ((0, 4), (2, 0, 1)), ((0, 5), (1, 0, 2)),
                      ((0, 6), (2, 1, 0)), ((0, 7), (1, 2, 0))]:
        expected[pair] = -(a+b)*f[mon]
        expected[(1, pair[1])] = a*f[mon]
    expected.update({
        (2, 4): (a-b)*c-(a+b)*f[1, 1, 1],
        (2, 5): -(a+b)*f[0, 1, 2],
        (2, 6): -b*f[1, 2, 0],
        (2, 7): -b*f[0, 3, 0],
        (3, 4): -(a+b)*f[1, 0, 2],
        (3, 5): -(a+b)*f[0, 0, 3],
        (3, 6): (2*a+b)*c-b*f[1, 1, 1],
        (3, 7): -b*f[0, 2, 1],
        (4, 6): a*f[3, 0, 0],
        (4, 7): a*f[2, 1, 0],
        (5, 6): a*f[2, 0, 1],
        (5, 7): (a+2*b)*c+a*f[1, 1, 1]})
    assert all(s.expand(equations[i]-expected.get(pair, 0)) == 0
               for i, pair in enumerate(PAIRS))
    residual = s.Matrix([[a-b, -a-b], [2*a+b, -b], [a+2*b, a]])
    for indices in combinations(range(3), 2):
        assert s.expand(residual[list(indices), :].det()
                        -2*(a*a+a*b+b*b)) == 0
    # Singular semisimple: the only possible form is psi_e2, with radical 5.
    null = (contraction(s.diag(1, -1, 0))*forms).nullspace()
    assert len(null) == 1
    assert rank((forms*null[0]).row_join(forms[:, 1+MONOMIALS.index((0, 0, 3))])) == 1
    assert rank(radical_matrix(forms*null[0])) == 3
    print('All diagonal (a,b,-a-b): full coefficient identities; '
          'three minors 2(a^2+ab+b^2); singular radical5: PASS')


def remaining_jordan_types(forms):
    # Every nonnilpotent, nonsemisimple traceless Jordan form scales and
    # conjugates to this matrix.  No parameter is removed by localization.
    jordan = s.diag(1, 1, -2)+E(0, 1)
    assert rank(contraction(jordan)*forms) == 11
    regular_nilpotent = E(0, 1)+E(1, 2)
    null = (contraction(regular_nilpotent)*forms).nullspace()
    assert len(null) == 1
    assert rank((forms*null[0]).row_join(forms[:, 1+MONOMIALS.index((3, 0, 0))])) == 1
    assert rank(radical_matrix(forms*null[0])) == 3
    minimal = E(0, 1)
    null = s.Matrix.hstack(*(contraction(minimal)*forms).nullspace())
    assert null.cols == 4
    image = forms*null
    expected = forms[:, [1+MONOMIALS.index(m) for m in MONOMIALS if m[1] == 0]]
    assert rank(image.row_join(expected)) == 4
    assert contraction(E(0, 1))*image == s.zeros(28, 4)
    assert contraction(E(2, 1))*image == s.zeros(28, 4)
    print('Nonnilpotent Jordan: no form; regular nilpotent: radical5; '
          'minimal nilpotent: common radical at least2: PASS')


def rational_normal_and_poisson_point(forms):
    Z = E(0, 2)+E(1, 0)+E(2, 1)
    assert Z**3 == s.eye(3) and s.trace(Z**2) == 0
    support = BASIS[:2]+[E(0, 2), E(1, 0), E(2, 1),
                         E(0, 1)-E(1, 2), E(1, 2)-E(2, 0)]
    assert rank(s.Matrix.hstack(*(m.reshape(9, 1) for m in support))) == 7
    assert all(s.trace(Z*m) == 0 for m in support)
    null = (contraction(Z)*forms).nullspace()
    assert len(null) == 1
    assert rank(radical_matrix(forms*null[0])) == 7
    point = cp.sum_objects([(1, cp.monopole_family()[0]),
                            (1, cp.monopole_family()[3])])
    assert not cp.jacobi(point)
    mixed = s.Matrix(8, 8, cp.coordinates(point)[10:74])
    engine_basis = [E(1, 1)-s.eye(3)/3, E(2, 2)-s.eye(3)/3,
                    E(1, 0), E(2, 0), E(1, 2), E(2, 1), -E(0, 1), -E(0, 2)]
    change = s.Matrix.hstack(*(coordinates(m) for m in engine_basis))
    gram = s.Matrix([[s.trace(x*y) for y in BASIS] for x in BASIS])
    mixed = change*mixed*change.T
    for coefficient_matrix in (mixed, mixed.T):
        operator = coefficient_matrix.T*gram
        assert rank(operator) == 7
        normal = sum((c*m for c, m in zip(operator.nullspace()[0], BASIS)),
                     s.zeros(3))
        assert s.trace(normal**2) == 0 and normal.det() != 0
        images = [sum((operator[j, i]*BASIS[j] for j in range(8)), s.zeros(3))
                  for i in range(8)]
        pullback = s.Matrix([s.trace(images[i]*r.bracket(images[j], images[k]))
                             for i, j, k in TRIPLES])
        assert rank(forms.row_join(pullback)) == 11
        assert rank(radical_matrix(pullback)) == 7
        assert radical_matrix(pullback)*operator.nullspace()[0] == s.zeros(28, 1)
    print('Rational common support and actual rank7 Poisson point: '
          'both normals regular semisimple, tr(Z^2)=0, radical exactly1: PASS')


def fixed_support_basis():
    """A rational ordered basis of Z0-perp, where Z0^3=I."""
    return BASIS[:2]+[E(0, 2), E(1, 0), E(2, 1),
                      E(0, 1)-E(1, 2), E(1, 2)-E(2, 0)]


def fixed_support_matrices():
    """Bracket matrix (8 by 21) and wedge matrix (10 by 21)."""
    support = fixed_support_basis()
    pairs = list(combinations(range(7), 2))
    bracket = s.Matrix.hstack(*(coordinates(r.bracket(support[i], support[j]))
                                for i, j in pairs))
    a, b = s.symbols('a b')
    fields = [r.field(x, a, b) for x in support]
    wedge, _ = coefficient_matrix([
        s.det(s.Matrix.hstack(fields[i], fields[j])) for i, j in pairs],
        (a, b), [(i, j) for i in range(4) for j in range(4-i)])
    return bracket, wedge.T


def second_compound(matrix):
    pairs = list(combinations(range(matrix.rows), 2))
    return s.Matrix([[matrix[i, k]*matrix[j, l]-matrix[i, l]*matrix[j, k]
                      for k, l in pairs] for i, j in pairs])


def fixed_support_equations(coefficients):
    """Both exact Jacobi halves for all 49 coefficients; require det != 0.

    Symbolic input is supported. The returned 8-by-10 and 10-by-8 matrices
    retain all equations; no root-pattern or symmetry ansatz is imposed.
    """
    assert coefficients.shape == (7, 7)
    bracket, wedge = fixed_support_matrices()
    compound = second_compound(coefficients)
    return (bracket*compound*wedge.T, wedge*compound*bracket.T)


def normalized_rankseven_seed():
    """Conjugate the known monopole mixed7 point to both rational supports."""
    engine_basis = [E(1, 1)-s.eye(3)/3, E(2, 2)-s.eye(3)/3,
                    E(1, 0), E(2, 0), E(1, 2), E(2, 1), -E(0, 1), -E(0, 2)]
    change = s.Matrix.hstack(*(coordinates(m) for m in engine_basis))
    family = cp.monopole_family()
    point = cp.sum_objects([(1, family[0]), (1, family[3])])
    mixed = change*s.Matrix(8, 8, cp.coordinates(point)[10:74])*change.T
    gram = s.Matrix([[s.trace(x*y) for y in BASIS] for x in BASIS])
    conjugations = []
    normal = E(0, 2)+E(1, 0)+E(2, 1)
    vectors = [s.eye(3)[:, i] for i in range(3)]+[
        s.Matrix(v) for v in [(1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)]]
    for side in (mixed, mixed.T):
        kernel = (side.T*gram).nullspace()[0]
        N = sum((c*m for c, m in zip(kernel, BASIS)), s.zeros(3))
        assert N**3 == -s.eye(3)
        krylov = next(K for v in vectors
                      if (K := s.Matrix.hstack(v, -N*v, N*N*v)).det())
        inverse = krylov.inv()
        assert inverse*(-N)*krylov == normal
        conjugations.append(s.Matrix.hstack(*(
            coordinates(inverse*m*krylov) for m in BASIS)))
    source = s.Matrix.hstack(*(coordinates(m) for m in fixed_support_basis()))
    left_inverse = (source.T*source).inv()*source.T
    transformed = conjugations[0]*mixed*conjugations[1].T
    seed = left_inverse*transformed*left_inverse.T
    assert source*seed*source.T == transformed
    expected = s.Matrix([
        [0, -1, 1, 0, -1, 0, -1],
        [-1, -1, 1, -1, 0, -1, -1],
        [0, -1, 1, 0, 2, 1, 1],
        [-1, 0, 0, 2, 1, 0, -1],
        [1, 1, 2, 1, 0, -1, 0],
        [0, -1, -1, 1, 0, -1, 0],
        [-1, -1, 0, 1, -1, 0, 1]])/3
    assert seed == expected and seed.det() == -s.Rational(1, 9)
    return seed


def fixed_support_seed_check():
    seed = normalized_rankseven_seed()
    halves = fixed_support_equations(seed)
    assert halves == (s.zeros(8, 10), s.zeros(10, 8))
    bracket, wedge = fixed_support_matrices()
    compound = second_compound(seed)
    columns = []
    for i in range(7):
        for j in range(7):
            direction = s.zeros(7)
            direction[i, j] = 1
            derivative = (second_compound(seed+direction)-compound
                          -second_compound(direction))
            columns.append((bracket*derivative*wedge.T).reshape(80, 1).col_join(
                (wedge*derivative*bracket.T).reshape(80, 1)))
    jacobian = s.Matrix.hstack(*columns)
    assert rank(jacobian) == rank(jacobian[:80, :]) == rank(jacobian[80:, :]) == 43
    print('Fixed rational support: Krylov-conjugate seed det=-1/9, '
          'both full Jacobi halves zero, 49-column derivative rank43: PASS')


def main(show=False):
    forms = threeform_space(show)
    diagonal_parameters(forms)
    remaining_jordan_types(forms)
    rational_normal_and_poisson_point(forms)
    fixed_support_seed_check()
    print('PASS: all rank-seven normal types. Full 49-coefficient '
          'Jacobi solutions and component membership remain separate questions.')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
