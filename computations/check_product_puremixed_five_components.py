"""Five components of the fixed pure-mixed Poisson scheme.

2026-12-10 / v0.63.  The complete classification is proved in the paper.
This checker certifies the full radial family, the common-kernel closed
condition, the 13-dimensional radial orbit with 17-dimensional tangent,
and a one-parameter limit from M whose smoothness puts all nilplane
families in M.  It does not claim a transverse local-ring presentation.
"""
from argparse import ArgumentParser
from itertools import combinations

import sympy as s

import check_product as cp
import check_product_puremixed_rankthree as r
import check_product_puremixed_rankseven_cartan as cartan
import check_product_puremixed_spectral_cubic as spectral

H = s.diag(2, -1, -1)
RADIAL = [H, r.elementary(0, 1), r.elementary(0, 2)]


def derived_stack(support):
    """Its kernel is the common kernel of all brackets of support elements."""
    return s.Matrix.vstack(*(r.bracket(x, y)
                              for x, y in combinations(support, 2)))


def all_radial_coefficients():
    coefficients = s.Matrix(3, 3, s.symbols('c0:9'))
    fields = [r.field(x, r.a, r.b) for x in RADIAL]
    assert all(s.expand(s.det(s.Matrix.hstack(x, y))) == 0
               for x, y in combinations(fields, 2))
    tensor = r.pure_tensor(RADIAL, RADIAL, coefficients)
    r.check_jacobi(tensor)
    assert s.expand(tensor[:2, 2:].det()) == 0
    assert cartan.rank(derived_stack(RADIAL)) == 2

    # A projectively conjugate form of the affine direct-sum support.
    affine = cartan.BASIS[:2]+[r.elementary(0, 2), r.elementary(1, 2)]
    stack = derived_stack(affine)
    assert cartan.rank(stack) == 1
    assert stack*s.eye(3)[:, :2] == s.zeros(stack.rows, 2)
    print('All nine radial coefficients: Jacobi and pointwise rank<=2; '
          'radial derived common-kernel dimension1 versus affine dimension2: PASS')


def radial_orbit_and_tangent(show=False):
    point = r.engine_bivector(r.pure_tensor(RADIAL, RADIAL, s.eye(3)), {})
    assert not cp.jacobi(point)
    mixed = s.Matrix(8, 8, cp.coordinates(point)[10:74])
    assert cartan.rank(mixed) == 3
    jacobian = s.Matrix(cp.derivative_matrix(point))[:, 10:74]
    orbit = s.Matrix(cp.parameter_matrix(point, [point]))[10:74, :]
    assert cartan.rank(jacobian) == 47 and cartan.rank(orbit) == 13
    assert jacobian*orbit == s.zeros(160, orbit.cols)
    certificate = cp.rank_certificate(jacobian.tolist())
    orbit_certificate = cp.rank_certificate(orbit.tolist())
    assert certificate[0] == 47 and certificate[3] == 90
    assert orbit_certificate[0] == 13 and orbit_certificate[3] == 88
    if show:
        print('Radial J0 certificate (rank, rows, columns, minor mod101):',
              certificate)
        print('Radial G times scale orbit certificate:', orbit_certificate)
    print('Explicit radial point: mixed3, pure Jacobi rank47/tangent17, '
          'G times scale orbit dimension13, transverse tangent dimension4: PASS')
    return point


def nilplane_limit_in_monopole(show=False):
    basis = spectral.BASIS
    columns = s.Matrix.hstack(*(x.reshape(9, 1) for x in basis))

    def coordinates(matrix):
        return columns.gauss_jordan_solve(matrix.reshape(9, 1))[0]

    g = s.Matrix([[1, 1, 1], [1, 2, 3], [1, 3, 6]])
    assert g.det() == 1
    source = cp.sum_objects(zip([1, 2, 3, 4], cp.monopole_family()))
    assert not cp.jacobi(source)
    change = s.Matrix.hstack(*(coordinates(g*x*g.inv()) for x in basis))
    moved = change*spectral.mixed_matrix(source)
    t = s.symbols('t', nonzero=True)
    one_parameter = s.diag(1/t, 1, 1)
    weights = s.diag(t, t, t*t, t*t, t, t, 1, 1)
    action = s.Matrix.hstack(*(coordinates(t*one_parameter*x*one_parameter.inv())
                               for x in basis))
    assert action == weights
    polynomial_path = weights*moved
    projection = polynomial_path.subs(t, 0)
    assert list(projection[6, :]) == [29, 3, 21, -5, 12, -5, 2, 2]
    assert list(projection[7, :]) == [-12, -1, -8, 3, -5, 3, -1, -1]
    assert projection[:6, :] == s.zeros(6, 8)
    point = cp.sum_objects((projection[i, j], cp.BASIS[10+8*i+j])
                           for i in range(8) for j in range(8))
    assert not cp.jacobi(point)
    assert cartan.rank(projection) == 2
    A = -sum((projection[6, j]*basis[j] for j in range(8)), s.zeros(3))
    B = -sum((projection[7, j]*basis[j] for j in range(8)), s.zeros(3))
    assert 3*A == s.Matrix([[32, 6, 6], [-63, -55, -36], [15, 15, 23]])
    assert 3*B == s.Matrix([[-13, -3, -3], [24, 23, 15], [-9, -9, -10]])
    jacobian = s.Matrix(cp.derivative_matrix(point))[:, 10:74]
    assert cartan.rank(jacobian) == 45
    certificate = cp.rank_certificate(jacobian.tolist())
    assert certificate[0] == 45 and certificate[3] == 45
    if show:
        print('Nilplane limit J0 certificate:', certificate)
    print('Exact monopole conjugation and regular 1PS limit: mixed2 in n_e0 '
          'tensor g, pure Jacobi rank45/tangent19, minor45 mod101: PASS')


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    arguments = parser.parse_args()
    all_radial_coefficients()
    radial_orbit_and_tangent(arguments.certificates)
    nilplane_limit_in_monopole(arguments.certificates)
    print('PASS: exact certificates for the five-component classification. '
          'Closed-family coverage and generic nonreducedness are proved in '
          'the manuscript; transverse length and multiplication are not determined.')


if __name__ == '__main__':
    main()
