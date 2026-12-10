"""General length-six transverse algebra of the fixed pure-mixed radial component.

2026-12-10 / v0.65.  All Jacobi computations use check_product's global 64 mixed
coordinates and 160 equations.  Exact rational elimination of the linear
part gives nine quadratic obstruction relations on a four-dimensional
transverse tangent space.  Their quotient has Hilbert function (1,4,1).
The manuscript's formal slice and Nakayama argument identifies the full
completed local ring; the computation does not assert a full-Poisson
component or a length for an arbitrary boundary point of D0.
"""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
from math import lcm

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as cp


def rank(matrix):
    return DomainMatrix.from_Matrix(matrix).rank()


def pivots(matrix):
    return list(DomainMatrix.from_Matrix(matrix).rref()[1])


def certificate(name, matrix, expected, show=False):
    assert rank(matrix) == expected
    integer = matrix.copy()
    for j in range(integer.cols):
        denominator = lcm(*(int(s.denom(x)) for x in integer[:, j]))
        integer[:, j] *= denominator
    data = cp.rank_certificate([[int(x) for x in row]
                                for row in integer.tolist()])
    assert data[0] == expected
    print(f'{name}: exact rank {expected}; nonzero minor mod101 {data[3]}: PASS')
    if show:
        print('  rows:', data[1])
        print('  columns:', data[2])
    return data


def radial_point():
    # H=diag(2,-1,-1) induces -3(a d_a+b d_b); E01,E02 are
    # negatives of vector-field basis elements 6,7 on each factor.
    mixed = s.zeros(8)
    for i in (0, 1):
        for j in (0, 1):
            mixed[i, j] = 9
    mixed[6, 6] = mixed[7, 7] = 1
    return cp.sum_objects((int(mixed[i, j]), cp.BASIS[10+8*i+j])
                          for i in range(8) for j in range(8))


def transverse_directions():
    # Indices are relative to the 64 mixed coordinates, beginning with 0.
    support = [{13: 1, 32: 1},
               {0: -1, 1: -1, 8: -1, 36: 1},
               {4: 1, 41: 1},
               {0: 1, 45: 1}]
    columns = []
    for terms in support:
        v = s.zeros(64, 1)
        for i, value in terms.items():
            v[i] = value
        columns.append(v)
    return s.Matrix.hstack(*columns)


def quadratic_relations():
    z = s.symbols('z0:4')
    relations = [z[0]**2, z[0]*z[1], z[0]*z[2]+z[1]*z[3],
                 z[0]*z[3], z[1]**2, z[1]*z[2],
                 z[2]**2, z[2]*z[3], z[3]**2]
    return z, relations


def full_transverse_obstruction(show=False):
    point = radial_point()
    assert not cp.jacobi(point)
    jacobian = s.Matrix(cp.derivative_matrix(point))[:, 10:74]
    orbit = s.Matrix(cp.parameter_matrix(point, [point]))[10:74, :]
    kernel = transverse_directions()
    assert jacobian*orbit == s.zeros(160, orbit.cols)
    assert jacobian*kernel == s.zeros(160, 4)
    certificate('Full fixed-pure Jacobi J0', jacobian, 47, show)
    certificate('Group and scale orbit D', orbit, 13, show)
    certificate('Orbit plus transverse kernel', orbit.row_join(kernel), 17, show)

    columns = pivots(jacobian)
    rows = pivots(jacobian.T)
    orbit_columns = pivots(orbit)
    # The 47 chosen normal coordinate vectors, 13 orbit directions and
    # 4 kernel directions are all 64 ambient mixed directions.
    basis = s.eye(64)[:, columns].row_join(orbit[:, orbit_columns]).row_join(kernel)
    certificate('Ambient formal-slice derivative', basis, 64, show)

    bivectors = [cp.sum_objects((int(kernel[i, j]), cp.BASIS[10+i])
                                for i in range(64)) for j in range(4)]
    monomial_pairs = list(combinations_with_replacement(range(4), 2))
    obstruction_columns = []
    for i, j in monomial_pairs:
        obj = (cp.jacobi(bivectors[i]) if i == j
               else cp.jacobi_derivative(bivectors[i], bivectors[j]))
        obstruction_columns.append(s.Matrix(cp.coordinates(obj, cp.TARGET, cp.TKEYS)))
    quadratic = s.Matrix.hstack(*obstruction_columns)
    certificate('J0 with all ten quadratic coefficients',
                jacobian.row_join(quadratic), 56, show)

    invertible = jacobian.extract(rows, columns)
    residual = quadratic-jacobian[:, columns]*invertible.inv()*quadratic[rows, :]
    assert residual[rows, :] == s.zeros(47, 10)
    certificate('Residual transverse quadrics', residual, 9, show)
    z, relations = quadratic_relations()
    monomials = [z[i]*z[j] for i, j in monomial_pairs]
    expected = s.Matrix([[s.Poly(f, *z).coeff_monomial(m) for m in monomials]
                         for f in relations])
    assert rank(expected) == 9
    assert rank(residual.col_join(expected)) == 9
    assert rank(quadratic.col_join(expected)) == 9
    print('The uncorrected family q_D+sum(z_i k_i) is exactly Poisson over A6: PASS')
    print('Exact residual quadratic row space equals the nine displayed relations: PASS')
    return z, relations


def artin_algebra(z, relations, show=False):
    cubic_monomials = [s.prod(z[i] for i in indices)
                      for indices in combinations_with_replacement(range(4), 3)]
    products = [s.expand(x*f) for x in z for f in relations]
    cubic_matrix = s.Matrix([[s.Poly(f, *z).coeff_monomial(m) for m in cubic_monomials]
                            for f in products])
    certificate('Linear multiples of the quadrics span all cubics', cubic_matrix, 20, show)
    groebner = s.groebner(relations, *z, domain=s.QQ)
    assert all(groebner.reduce(m)[1] == 0 for m in cubic_monomials)
    socle_generator = z[0]*z[2]
    assert groebner.reduce(socle_generator)[1] != 0
    pairing = s.zeros(4)
    for i in range(4):
        for j in range(4):
            remainder = s.expand(groebner.reduce(z[i]*z[j])[1])
            pairing[i, j] = -remainder.coeff(z[1]*z[3])
            assert s.expand(remainder-pairing[i, j]*groebner.reduce(socle_generator)[1]) == 0
    assert pairing == s.Matrix([[0,0,1,0],[0,0,0,-1],[1,0,0,0],[0,-1,0,0]])
    assert pairing.det() == 1
    print('Hilbert function (1,4,1), length6, maximal-ideal cube zero, '
          'one-dimensional socle and nondegenerate multiplication pairing: PASS')


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    args = parser.parse_args()
    z, relations = full_transverse_obstruction(args.certificates)
    artin_algebra(z, relations, args.certificates)
    print('PASS: fixed-P0 radial transverse length-six Gorenstein algebra. '
          'The full local-ring identification follows from the formal slice and Nakayama argument.')


if __name__ == '__main__':
    main()
