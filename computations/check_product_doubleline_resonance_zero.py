"""2026-12-08 / v0.46: zero F resonance, length four and full membership.

Exact identities over QQ and rational parameter fields.  The constant-T
family belongs to Q_x^(4), whose general transverse ring is
C[[z,w]]/(z^2,w^2).  Nonconstant T belongs to E_y^dl.  Boundary membership
uses irreducibility/closedness as proved in the manuscript; no general
local-ring claim is transferred to the boundary points themselves.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_log_minimal as previous

base, regular, engine = previous.base, previous.regular, previous.engine
general = previous.general
a, b, c, d = base.coords
k, tau, r0, r1, w0, w1 = s.symbols('k tau r0 r1 w0 w1')
u, v, e = s.symbols('u v e')


def linear_family():
    return previous.family(k*c, -1, 0, tau*c,
                           rr=r0+r1*c, ww=w0+w1*c)


def full_family():
    return previous.family(u+v*c, -1-v, 0, tau,
                           rr=r0+r1*c, ww=w0+w1*c) + general.six(
                               [e*a*a, 0, 0, e*a*v*c, -e*a*v*d, 0])


def normalized_family():
    return full_family().subs({u: 0, tau: 1, r0: 0, r1: 0, w0: 0, w1: 1})


def swap(pi):
    permutation = (2, 3, 0, 1)
    return pi.subs({a: c, b: d, c: a, d: b}, simultaneous=True).extract(
        permutation, permutation)


def exact_rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def rational_coordinates(obj):
    """Extract target coordinates, verifying every affine coefficient.

    The sparse engine's structural equality assumes rational constants;
    here rational functions must be simplified before comparison.
    """
    flat = engine.flat(obj)
    values = [s.factor(flat.get(key, 0)) for key in engine.TKEYS]
    reconstructed = engine.flat(engine.sum_objects(zip(values, engine.TARGET)))
    assert all(s.cancel(flat.get(key, 0)-reconstructed.get(key, 0)) == 0
               for key in set(flat) | set(reconstructed))
    return s.Matrix(values)


def universal_directions():
    """Explicit full-84 Jacobi-kernel sections; indices start at zero."""
    entries = [
        {7: -1/(e*v*v), 15: -1/(e*v), 23: -(3*v+1)/(e*v),
         40: 1/e, 50: 3/(e*v), 56: 1},
        {5: -2/(e*v), 7: -1/(e*e*v**3), 10: -1/(e*v),
         15: -1/(e*e*v*v), 18: -(3*v+1)/(e*v),
         23: -(3*v+1)/(e*e*v*v), 40: 1/(e*e*v),
         41: (v+1)/(e*v), 50: 3/(e*e*v*v),
         54: -3/(e*v), 57: 1}]
    delta = s.zeros(84, 2)
    for j, values in enumerate(entries):
        for i, value in values.items():
            delta[i, j] = value
    return delta


def quadratic_columns(delta):
    objects = [engine.sum_objects(zip(delta[:, j], engine.BASIS)) for j in range(2)]
    return s.Matrix.hstack(
        rational_coordinates(engine.jacobi(objects[0])),
        rational_coordinates(engine.jacobi_derivative(objects[0], objects[1])),
        rational_coordinates(engine.jacobi(objects[1])))


def universal_quadratic_obstruction(show=False):
    pi = normalized_family()
    J = s.Matrix(engine.derivative_matrix(regular.dictionary(pi)))
    delta = universal_directions()
    base.zero(J*delta)
    rule = {v: 3, e: 1}
    J0 = J.subs(rule)
    columns = list(J0.rref()[1])
    A = J[:, columns]
    rows = list(A.subs(rule).T.rref()[1])
    assert len(columns) == len(rows) == 65
    Q = quadratic_columns(delta)
    # Project off the image of the full Jacobi derivative, over QQ(v,e).
    augmented = A[rows, :].row_join(Q[rows, :])
    reduced, pivots = DomainMatrix.from_Matrix(augmented).to_field().rref()
    assert pivots == tuple(range(65))
    correction = reduced.to_Matrix()[:, 65:]
    obstruction = (Q-A*correction).applyfunc(s.factor)
    alpha = 3*(v+1)/(2*e*v)
    base.zero(obstruction[:, 1]-alpha*obstruction[:, 0])
    assert DomainMatrix.from_Matrix(obstruction).to_field().rank() == 2
    certificate = obstruction.subs(rule)
    assert certificate[76, 0] == 0 and certificate[76, 2] != 0
    assert certificate[137, 0] != 0
    z, w = s.symbols('z w')
    equations = list(certificate*s.Matrix([z*z, z*w, w*w]))
    assert list(s.groebner(equations, z, w)) == [z*z+2*z*w, w*w]
    if show:
        print('universal image columns', columns)
        print('universal image rows', rows)
        print('universal polar relation alpha=', alpha)
    print('Universal two kernel sections and relative quadratic obstruction '
          'rank exactly 2 over QQ(v,e): PASS')
    return J, delta, Q


def certify(show=False):
    pi = full_family()
    parameters = (u, v, tau, e, r0, r1, w0, w1)
    base.zero(base.jacobi(pi))
    general.globality(pi, parameters)
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    assert s.expand(pf-a*a*(tau-e*u)) == 0
    # Three target fields D,C,P suffice uniformly for all mixed terms.
    Dfield = s.Matrix([0, 1])
    Cfield = s.Matrix([u+v*c, r0+r1*c-(1+v)*d])
    Pfield = s.Matrix([tau+e*v*c, w0+w1*c-e*v*d])
    base.zero(s.Matrix([pi[0, 2], pi[0, 3]])-a*Dfield)
    base.zero(s.Matrix([pi[1, 2], pi[1, 3]])-
              (Cfield+(1+v)*b*Dfield+a*Pfield))
    J, delta, Q = universal_quadratic_obstruction(show)
    rule = {v: 3, e: 1}
    normalized = normalized_family()
    point = regular.dictionary(normalized.subs(rule))
    actual = s.Matrix(engine.parameter_matrix(point, [
        regular.dictionary(normalized.diff(z).subs(rule)) for z in (v, e)] + [point]))
    J0 = J.subs(rule)
    integer_delta = delta.subs(rule)*s.diag(9, 27)
    base.zero(J0*actual)
    base.zero(J0*integer_delta)
    integer_quadratics = quadratic_columns(integer_delta)
    matrices = [J0, actual, actual.row_join(integer_delta), J0.row_join(integer_quadratics)]
    for label, matrix, rank, minor in zip(
            ('J', 'D', '[D|delta]', '[J|quadratics]'),
            matrices, (65, 17, 19, 67), (18, 77, 81, 5)):
        assert exact_rank(matrix) == rank
        assert all(value.is_Integer for value in matrix)
        certificate = engine.rank_certificate(matrix.tolist())
        assert certificate[0] == rank and certificate[3] == minor
        print(label, 'exact rank', rank, 'minor mod101', certificate[3])
        if show:
            print(label, 'certificate', certificate)
    assert exact_rank(s.Matrix(8, 8, engine.coordinates(point)[10:74])) == 3
    base.zero(base.jacobi(swap(pi)))
    general.globality(swap(pi), parameters)
    print('Full eight-parameter family, both factors, Pfaffian and '
          'mixed rank <=3; certification point: PASS')


def linear_membership():
    pi = linear_family()
    base.zero(base.jacobi(pi))
    general.globality(pi, (k, tau, r0, r1, w0, w1))
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    assert s.expand(pf-tau*a*a*c) == 0
    permutation = (2, 3, 0, 1)
    swapped = pi.subs({a: c, b: d, c: a, d: b}, simultaneous=True)
    swapped = swapped.extract(permutation, permutation)/(-k)
    phi = s.Matrix([a, b, c/(k+tau*c), k*d/(k+tau*c)])
    inverse = {c: k*c/(1-tau*c), d: d/(1-tau*c)}
    jac = phi.jacobian(base.coords)
    moved = (jac*swapped*jac.T).subs(inverse, simultaneous=True)
    Q = c*(1-tau*c)/k
    L = (1-tau*c)/k
    F = tau*c*c*(1-tau*c)/k
    R = r0/k+(w0-tau*r0/k)*c
    W = r1/k+(w1-tau*r1/k)*c
    expected = previous.family(Q, L, F, 0, rr=R, ww=W)
    base.zero(moved-expected)
    base.zero(phi.subs(inverse, simultaneous=True)-s.Matrix(base.coords))
    assert s.det(s.Matrix([[k, tau, 0], [0, 1, 0], [0, 0, k]])) == k*k
    base.zero(base.jacobi(expected))
    assert s.expand(Q*s.diff(F, c)-(s.diff(Q, c)+L)*F) == 0
    print('F=0, T=tau*c: universal Jacobi/globality, exact factor swap and '
          'projective inversion to E_y^dl: PASS')
    print('All k=0 values are polynomial limits with arbitrary R,W retained; '
          'membership uses closedness as in the text.')


def main(show=False):
    certify(show)
    linear_membership()
    print('General transverse length four and full component membership '
          'use the relative formal and irreducibility arguments in the text.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
