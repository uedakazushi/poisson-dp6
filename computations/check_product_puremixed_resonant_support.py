"""Four-dimensional Lie supports and the resonant pure-mixed family.

2026-12-10 / v0.59.  Uses the shared projective-field and 84-coordinate engines.
The unrestricted target has all 32 coefficients.  Checks retain both Cartan
weights, including zero weights, and the whole six-parameter resonant family.
Component membership also uses the geometric irreducibility and degeneration
argument in product_puremixed_resonant_support.tex; a rank alone is not used
as a membership criterion.
"""
from argparse import ArgumentParser

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as engine
import check_product_puremixed_rankthree as ranks
import check_product_puremixed_ss as ss

A_COORD, B_COORD, C_COORD, D_COORD = ranks.COORDS
X = ranks.elementary(0, 1)
Y = ranks.elementary(1, 2)
Z = ranks.elementary(0, 2)
H = s.diag(s.Rational(1, 3), s.Rational(1, 3), -s.Rational(2, 3))
RESONANT_SUPPORT = (H, X, Y, Z)


def traceless_matrix(values):
    return s.Matrix([[values[0], values[1], values[2]],
                     [values[3], values[4], values[5]],
                     [values[6], values[7], -values[0]-values[4]]])


def wedge(left, right):
    return s.expand(s.det(s.Matrix.hstack(
        ranks.field(left, C_COORD, D_COORD),
        ranks.field(right, C_COORD, D_COORD))))


def target_coefficients(polynomial):
    return s.Poly(s.expand(polynomial), C_COORD, D_COORD).coeffs()


def exact_rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def coefficient_matrix(expressions, variables):
    polynomials = [s.Poly(s.expand(value), *variables) for value in expressions]
    monomials = sorted(set().union(*(set(poly.monoms()) for poly in polynomials)))
    return s.Matrix([[poly.coeff_monomial(mon) for mon in monomials]
                     for poly in polynomials])


def resonant_conditions(target):
    aa, bb, cc, dd = target
    return (target_coefficients(wedge(aa, cc))
            + target_coefficients(wedge(aa, dd)+wedge(bb, cc))
            + list(ranks.bracket(aa, bb))
            + list(ranks.bracket(aa, cc))
            + list(ranks.bracket(bb, cc)-ranks.bracket(aa, dd))
            + list(ranks.bracket(cc, dd)))


def all_cartan_weights(target):
    """Universal Jacobi identities, with no Cartan weight inverted."""
    lam, mu = s.symbols('lambda_weight mu_weight')
    cartan = s.diag(2*lam+mu, mu-lam, -lam-2*mu)/3
    source = (cartan, X, Y, Z)
    aa, bb, cc, dd = target
    assert ranks.bracket(cartan, X) == lam*X
    assert ranks.bracket(cartan, Y) == mu*Y
    assert ranks.bracket(cartan, Z) == (lam+mu)*Z
    assert ranks.bracket(X, Y) == Z
    assert ranks.bracket(X, Z) == ranks.bracket(Y, Z) == s.zeros(3)
    source_part = (lam*wedge(aa, bb)*ranks.field(X, A_COORD, B_COORD)
                   + mu*wedge(aa, cc)*ranks.field(Y, A_COORD, B_COORD)
                   + ((lam+mu)*wedge(aa, dd)+wedge(bb, cc))
                   * ranks.field(Z, A_COORD, B_COORD))
    target_part = (
        -mu*A_COORD**2*B_COORD*ranks.field(
            ranks.bracket(aa, bb), C_COORD, D_COORD)
        + (lam+mu)*B_COORD**2*ranks.field(
            ranks.bracket(aa, cc), C_COORD, D_COORD)
        + A_COORD*B_COORD**2*ranks.field(
            ranks.bracket(bb, cc)-mu*ranks.bracket(aa, dd), C_COORD, D_COORD)
        - B_COORD**3*ranks.field(ranks.bracket(cc, dd), C_COORD, D_COORD))
    actual = ss.jacobi(ranks.pure_tensor(source, target, s.eye(4)))
    expected = [-value for value in list(target_part)+list(source_part)]
    ss.zero([value-wanted for value, wanted in zip(actual, expected)])
    print('Both Cartan weights and all 32 target coefficients: universal Jacobi identities PASS')


def unrestricted_target():
    variables = s.symbols('target:32')
    target = tuple(traceless_matrix(variables[8*i:8*i+8]) for i in range(4))
    all_cartan_weights(target)
    bivector = ranks.pure_tensor(RESONANT_SUPPORT, target, s.eye(4))
    actual = []
    for expression in ss.jacobi(bivector):
        actual.extend(s.Poly(expression, *ranks.COORDS).coeffs())
    expected = resonant_conditions(target)
    matrix = coefficient_matrix(actual+expected, variables)
    cut = len(actual)
    dimensions = (exact_rank(matrix[:cut, :]), exact_rank(matrix[cut:, :]),
                  exact_rank(matrix))
    assert dimensions == (52, 52, 52)
    print('Resonant all-32 Jacobi and structural quadratic ideals: QQ spans 52/52/52 PASS')


def normal_family():
    r, q, beta, gamma, epsilon, zeta = s.symbols('r q beta gamma epsilon zeta')
    bb = s.Matrix([[q/3, beta, gamma],
                   [0, q/3, 0],
                   [0, -3*r/2, -2*q/3]])
    dd = s.Matrix([[-r/2, epsilon, zeta],
                   [0, r, q],
                   [0, 0, -r/2]])
    return (X, bb, Z, dd), (r, q, beta, gamma, epsilon, zeta)


def normalized_solution():
    bvars, dvars = s.symbols('b:8'), s.symbols('d:8')
    bb, dd = traceless_matrix(bvars), traceless_matrix(dvars)
    conditions = resonant_conditions((X, bb, Z, dd))
    matrix, rhs = s.linear_eq_to_matrix(conditions, bvars+dvars)
    assert rhs == s.zeros(matrix.rows, 1) and exact_rank(matrix) == 10
    solution = next(iter(s.linsolve(conditions, bvars+dvars)))
    substitutions = dict(zip(bvars+dvars, solution))
    actual = (X, bb.subs(substitutions), Z, dd.subs(substitutions))
    target, parameters = normal_family()
    rule = dict(zip(parameters, (dvars[4], dvars[5], bvars[1], bvars[2],
                                 dvars[1], dvars[2])))
    for found, expected in zip(actual, target):
        ss.zero(found-expected.subs(rule))
    bivector = ranks.pure_tensor(RESONANT_SUPPORT, target, s.eye(4))
    ranks.check_jacobi(bivector)
    r, q = parameters[:2]
    flattened = s.Matrix.hstack(*(value.reshape(9, 1) for value in target))
    minor_r = s.factor(flattened.extract((1, 2, 7, 4), range(4)).det())
    minor_q = s.factor(flattened.extract((1, 2, 0, 5), range(4)).det())
    assert minor_r == 3*r*r/2 and minor_q == -q*q/3
    assert flattened.subs({r: 0, q: 0}).rank() == 2
    print('Complete normalized linear system rank 10; six-parameter family; rank 4 iff (r,q)!=0 PASS')


def degeneration():
    t = s.symbols('t')
    diagonal = s.diag(s.Rational(1, 2), -s.Rational(1, 2), 0)
    nilpotent_deformation = X+t*diagonal
    source = (H, nilpotent_deformation, Y, Z)
    coefficients = s.Matrix([[t*t/4, 1, 0, 0], [1, 1, 0, 0],
                             [0, 0, -t, 1], [0, 0, 1, 0]])
    path = ranks.pure_tensor(source, source, coefficients)
    ranks.check_jacobi(path)
    plus, minus = H/2+nilpotent_deformation/t, H/2-nilpotent_deformation/t
    uplus, uminus = Z, Z-t*Y
    split = (plus, uplus, minus, uminus)
    blocks = s.diag(t+t*t/2, 1/t, -t+t*t/2, -1/t)
    ss.zero(path-ranks.pure_tensor(split, split, blocks))
    ss.zero([wedge(plus, uplus), wedge(minus, uminus)])
    for left in (plus, uplus):
        for right in (minus, uminus):
            ss.zero(ranks.bracket(left, right))
    ss.zero([blocks.det()+(t-2)*(t+2)/4])
    assert s.Matrix.hstack(*(value.reshape(9, 1) for value in split)).rank() == 4
    star = ranks.pure_tensor(RESONANT_SUPPORT, (X, H+X, Z, Y), s.eye(4))
    ss.zero(path.subs(t, 0)-star)
    print('Actual polynomial Poisson degeneration; two commuting collinear planes; affine blocks PASS')
    return ranks.engine_bivector(star, {})


def smooth_point(point, show):
    coordinates = engine.coordinates(point)
    sparse = {i: value for i, value in enumerate(coordinates) if value}
    assert sparse == {24: 1, 49: -1, 59: 1, 64: 1, 70: -1}
    assert not engine.jacobi(point)
    assert s.Matrix(8, 8, coordinates[10:74]).rank() == 4
    jacobian = s.Matrix(engine.derivative_matrix(point))[:, 10:74]
    assert exact_rank(jacobian) == 48
    assert all(value.q == 1 for value in jacobian)
    certificate = engine.rank_certificate([[int(value) for value in row]
                                           for row in jacobian.tolist()])
    assert certificate[0] == 48 and certificate[3] == 97
    print('Distinguished pure point: J0 exact QQ rank 48; minor 97 mod101 PASS')
    if show:
        print('  point:', sparse)
        print('  rows:', certificate[1])
        print('  mixed columns:', certificate[2])


def main(show=False):
    unrestricted_target()
    normalized_solution()
    smooth_point(degeneration(), show)
    print('PASS: resonant support equations, complete normal family, degeneration, and smooth-point certificate.')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
