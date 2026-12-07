"""Three components of the fixed A=B=0 Poisson scheme.

2026-12-07 / v0.38. These are components of the 64-variable pure-mixed
subscheme, not additional components of the full 84-variable Poisson scheme.
Exact complementary rank certificates also show that the pure-mixed scheme
is smooth of dimension 16 at a general SS point and dimension 9 at Casimir.
"""
from argparse import ArgumentParser
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product as e
import check_product_puremixed_ss as ss
import check_product_puremixed_rankthree as ranks


def certify(name, point, parameters, jrank, drank, jminor, dminor,
            mixed_rank, show=False):
    assert not e.jacobi(point)
    coordinates = e.coordinates(point)
    assert not any(coordinates[:10] + coordinates[74:])
    assert s.Matrix(8, 8, coordinates[10:74]).rank() == mixed_rank
    J = s.Matrix(e.derivative_matrix(point))[:, 10:74]
    full_D = s.Matrix(e.parameter_matrix(point, parameters))
    assert full_D[:10, :] == s.zeros(10, full_D.cols)
    assert full_D[74:, :] == s.zeros(10, full_D.cols)
    D = full_D[10:74, :]
    assert J*D == s.zeros(160, D.cols)
    assert jrank + drank == 64
    for label, matrix, rank, minor in [
            ('J0', J, jrank, jminor), ('D0', D, drank, dminor)]:
        assert all(q.q == 1 for q in matrix)
        values = [[int(q) for q in row] for row in matrix.tolist()]
        actual = e.rank_certificate(values)
        assert actual[0] == rank and actual[3] == minor
        assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank
        print(f'{name}: {label} QQ rank {rank}, minor {minor} mod101 PASS')
        if show:
            print(' rows:', actual[1])
            print(' columns:', actual[2])


def affine_support_classification():
    """All invertible tensors between two specified embedded aff(1)^2 supports.

    The all-rank-four conclusion also uses the elementary decomposable-line
    argument in the manuscript. This checks the complete coefficient system,
    both eight-dimensional linear solution spaces, and constant conjugacies.
    It does not classify arbitrary four-dimensional projective-field supports.
    """
    from itertools import combinations
    a, b, c, d = ss.COORDS
    H = s.diag(-s.Rational(1, 3), s.Rational(2, 3), -s.Rational(1, 3))
    P = ranks.elementary(1, 2)
    K = s.diag(-s.Rational(2, 3), s.Rational(1, 3), s.Rational(1, 3))
    Q = -ranks.elementary(0, 2)
    support = (H, P, K, Q)
    fields = [ranks.field(M, a, b) for M in support]
    expected_fields = [s.Matrix([a, 0]), s.Matrix([b, 0]),
                       s.Matrix([a, b]), s.Matrix([a*b, b*b])]
    assert fields == expected_fields
    # The convention M -> X_M reverses the matrix Lie bracket.
    assert ranks.bracket(H, P) == P
    assert ranks.bracket(K, Q) == -Q
    assert all(ranks.bracket(X, Y) == s.zeros(3)
               for X in (H, P) for Y in (K, Q))
    pairs = list(combinations(range(4), 2))
    wedges = [s.det(s.Matrix.hstack(fields[i], fields[j])) for i, j in pairs]
    assert wedges == [0, a*b, a*b*b, b*b, b**3, 0]
    expected_kernel = [s.eye(6)[:, 0], s.eye(6)[:, 5]]
    assert ranks.polynomial_kernel(wedges, (a, b)) == expected_kernel
    # On the kernel line, the Pluecker equation is precisely uv=0.
    x, y = s.symbols('x y')
    plucker = [x, 0, 0, 0, 0, y]
    assert plucker[0]*plucker[5]-plucker[1]*plucker[4]+plucker[2]*plucker[3] == x*y

    variables = s.symbols('r:16')
    R = s.Matrix(4, 4, variables)
    general = ranks.pure_tensor(support, support, R)
    all_coefficients = []
    for expression in ss.jacobi(general):
        all_coefficients.extend(s.Poly(expression, a, b, c, d).coeffs())
    cross_pairs = [(0, 2), (0, 3), (1, 2), (1, 3)]
    equations = []
    for internal in ((0, 1), (2, 3)):
        for cross in cross_pairs:
            equations.append(R.extract(internal, cross).det())
            equations.append(R.extract(cross, internal).det())
    # Both lists generate the same quadratic vector space over QQ, hence
    # exactly the same ideal, without inverting any tensor coefficient.
    polynomials = [s.Poly(q, *variables) for q in all_coefficients+equations]
    monomials = sorted(set().union(*(set(q.monoms()) for q in polynomials)))
    matrix = s.Matrix([[q.coeff_monomial(m) for m in monomials] for q in polynomials])
    first = matrix[:len(all_coefficients), :]
    second = matrix[len(all_coefficients):, :]
    assert ss.exact_rank(first) == ss.exact_rank(second) == ss.exact_rank(matrix) == 16

    alpha, beta, gamma, delta, epsilon, zeta, eta, theta = s.symbols(
        'alpha beta gamma delta epsilon zeta eta theta')
    block1 = s.Matrix([[alpha, beta], [gamma, delta]])
    block2 = s.Matrix([[epsilon, zeta], [eta, theta]])
    diagonal = s.diag(block1, block2)
    antidiagonal = s.zeros(4)
    antidiagonal[:2, 2:] = block1
    antidiagonal[2:, :2] = block2
    for coefficient in (diagonal, antidiagonal):
        ss.zero(ss.jacobi(ranks.pure_tensor(support, support, coefficient)))

    # The projective transposition of homogeneous coordinates 0 and 1
    # exchanges the two embedded aff(1) ideals, with all four signs negative.
    exchange = s.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    assert [exchange*M*exchange for M in support] == [-K, -Q, -H, -P]

    # The two commuting unipotent conjugacies act independently on the ideals.
    t, z = s.symbols('t z')
    T = s.eye(3)-t*P+z*Q
    assert T.det() == 1
    assert T.inv() == s.eye(3)+t*P-z*Q
    assert [s.expand(T*M*T.inv()) for M in support] == [H+t*P, P, K+z*Q, Q]
    def shear(tvalue, zvalue):
        return s.Matrix([[1, 0, 0, 0], [tvalue, 1, 0, 0],
                         [0, 0, 1, 0], [0, 0, zvalue, 1]])
    left = shear(-gamma/alpha, -eta/epsilon)
    right = shear(-beta/alpha, -zeta/epsilon)
    normal = s.diag(alpha, delta-beta*gamma/alpha,
                    epsilon, theta-zeta*eta/epsilon)
    ss.zero(left*diagonal*right.T-normal)
    normalized_tensor = ranks.pure_tensor(support, support, normal)
    expected = ss.family().subs({
        ss.lam: alpha, ss.mu: delta-beta*gamma/alpha,
        ss.kappa: epsilon, ss.w: theta-zeta*eta/epsilon,
        ss.u: 0, ss.v: 0})
    ss.zero(normalized_tensor-expected)
    print('Embedded aff(1)^2 supports: full quadratic ideal, two block families, '
          'constant exchange/shears, and all-rank-four F4 membership: PASS')


def main(show=False):
    affine_support_classification()
    toric = [e.wedge(e.VX[i], e.VY[j]) for i in range(2) for j in range(2)]
    for i, left in enumerate(toric):
        assert not e.jacobi(left)
        for right in toric[i+1:]:
            assert not e.jacobi_derivative(left, right)
    point = e.sum_objects(zip([2, 3, 5, 7], toric))
    certify('Cartan component', point, toric, 48, 16, 59, 37, 2, show)

    family = ss.family().subs({ss.u: 0, ss.v: 0})
    ss.zero(ss.jacobi(family))
    a, b, c, d = ss.COORDS
    pf = family[0, 1]*family[2, 3] - family[0, 2]*family[1, 3] + family[0, 3]*family[1, 2]
    ss.zero([pf + b*d*(ss.kappa+ss.w*b*d)*(ss.lam*a*c+ss.mu*b*d)])
    for wvalue, name, jminor, dminor, mixed in [
            (7, 'F4 pure-zero component', 64, 42, 4),
            (0, 'SS pure-zero smooth point', 35, 71, 3)]:
        rule = {ss.lam: 2, ss.kappa: 3, ss.mu: 5, ss.w: wvalue}
        point = ss.dictionary(family, rule)
        parameters = [ss.dictionary(family.diff(x), rule)
                      for x in [ss.lam, ss.kappa, ss.mu, ss.w]]
        certify(name, point, parameters, 48, 16, jminor, dminor, mixed, show)

    casimir, diagonal = e.casimir_example()
    assert all(not e.lie_derivative(z, casimir) for z in diagonal)
    certify('Casimir pure-zero component', casimir, [casimir],
            55, 9, 100, 97, 8, show)
    assert s.Matrix(e.parameter_matrix(casimir, [])).rank() == 8
    L = 1+a*c+b*d
    C = s.zeros(4)
    for ij, value in zip([(0, 2), (0, 3), (1, 2), (1, 3)],
                         [L*(1+a*c), L*a*d, L*b*c, L*(1+b*d)]):
        C[ij], C[ij[::-1]] = value, -value
    assert ss.dictionary(C) == casimir
    assert s.expand(C[0, 2]*C[1, 3]-C[0, 3]*C[1, 2]-L**3) == 0
    print('PASS: universal families, three fixed-pure components, SS and Casimir smoothness.')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
