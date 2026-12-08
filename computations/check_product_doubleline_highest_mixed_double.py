"""2026-12-08 / v0.48: highest-coefficient boundary and mixed-Pfaffian doubles.

The one-parameter family and its exchange have dimension 17 and general
transverse ring QQ[[z]]/(z^2), with the geometric proof over C in the paper.
Universal kernel sections, exact tangent and obstruction ranks, full
Poisson/globality identities, generic boundary normalization and an actual
regular-boundary deformation are checked. No cached inputs are required.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_log_general as general
from check_product_doubleline_resonance_zero import rational_coordinates

base, regular, engine = general.base, general.regular, general.engine
a, b, c, d = base.coords
e = s.symbols('e')


def family():
    return general.six([a+e*a**3, 0, a*(a-2),
                        1+(a+2)*c, c-2*d+b*(a-4), 1+4*c])


def swap(pi):
    permutation = (2, 3, 0, 1)
    return pi.subs({a: c, b: d, c: a, d: b}, simultaneous=True).extract(
        permutation, permutation)


def exact_rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def universal_direction():
    """Fix free coordinate 63=1, the other free coordinates=0.

    Select lexicographic independent columns and rows at e=2, solve over
    QQ(e), and verify all 160 equations. The resulting denominator is
    4*(44*e+5); no direction is merely inferred from a single fiber.
    """
    J = s.Matrix(engine.derivative_matrix(regular.dictionary(family())))
    columns = J.subs(e, 2).rref()[1]
    selected = J[:, list(columns)]
    rows = selected.subs(e, 2).T.rref()[1]
    assert len(columns) == len(rows) == 66 and 63 not in columns
    augmented = selected[list(rows), :].row_join(-J[list(rows), [63]])
    reduced, pivots = DomainMatrix.from_Matrix(augmented).to_field().rref()
    assert pivots == tuple(range(66))
    solution = reduced.to_Matrix()[:, 66]
    delta = s.zeros(84, 1)
    delta[63] = 1
    for i, column in enumerate(columns):
        delta[column] = s.factor(solution[i])
    base.zero((J*delta).applyfunc(s.cancel))
    assert s.expand(s.lcm([s.denom(x) for x in delta])-4*(44*e+5)) == 0
    return J, delta


def integral_columns(matrix):
    result = matrix.copy()
    for j in range(result.cols):
        result[:, j] *= s.ilcm(*[s.denom(x) for x in result[:, j]])
    return [[int(x) for x in row] for row in result.tolist()]


def certify(show=False):
    pi = family()
    base.zero(base.jacobi(pi))
    general.globality(pi, (e,))
    base.zero(base.jacobi(swap(pi)))
    general.globality(swap(pi), (e,))
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    base.zero([pf-a*((e*a*a+a-1)+(1+4*e)*a*a*c)])
    # Explicit rank-three mixed decomposition, independent of e.
    X = [a*a-2*a, a*b-4*b]
    C = [1+2*c, c-2*d]
    mixed = general.six([0, 0, X[0], C[0]+a*c, X[1]+C[1], 0])
    pure = general.six([a+e*a**3, 0, 0, 0, 0, 1+4*c])
    base.zero(pi-mixed-pure)
    coordinates = engine.coordinates(regular.dictionary(pi))
    assert exact_rank(s.Matrix(8, 8, coordinates[10:74])) == 3
    # Nonseparability of the bihomogeneous Pfaffian: tensor rank two.
    x0, x1, y0, y1 = s.symbols('x0 x1 y0 y1')
    R = (e*x1*x1+x0*x1-x0*x0)*y0+(1+4*e)*x1*x1*y1
    assert s.gcd(s.diff(R, y0), s.diff(R, y1)) == 1
    assert s.cancel(x0**3*y0**3*pf.subs(
        {a: x1/x0, c: y1/y0}, simultaneous=True)-x1*y0*y0*R) == 0
    assert s.det(s.Matrix([[-1, 0], [e, 1+4*e]])) == -1-4*e
    J, delta = universal_direction()
    J0 = J.subs(e, 2)
    point = regular.dictionary(pi.subs(e, 2))
    D = s.Matrix(engine.parameter_matrix(point, [point, regular.dictionary(pi.diff(e))]))
    epsilon = delta.subs(e, 2)
    epsilon *= s.ilcm(*[s.denom(x) for x in epsilon])
    epsilon /= s.igcd(*list(epsilon))
    obstruction = rational_coordinates(engine.jacobi(
        engine.sum_objects(zip(epsilon, engine.BASIS))))
    base.zero(J0*D)
    base.zero(J0*epsilon)
    expected = [(J0, 66, 36), (D, 17, 1),
                (D.row_join(epsilon), 18, 48),
                (J0.row_join(obstruction), 67, 85)]
    for name, (matrix, wanted_rank, wanted_minor) in zip(
            ('J', 'D', '[D|delta]', '[J|Jac(delta)]'), expected):
        assert exact_rank(matrix) == wanted_rank
        values = integral_columns(matrix)
        rank, rows, columns, minor = engine.rank_certificate(values)
        assert rank == wanted_rank and minor == wanted_minor
        assert engine.det_mod([[values[i][j] for j in columns] for i in rows]) == minor
        print(f'{name}: exact QQ rank {rank}; nonzero minor mod 101 = {minor}: PASS')
        if show:
            print('  rows', rows)
            print('  columns', columns)
    if show:
        print('  universal transverse direction', {i: str(x) for i, x in enumerate(delta) if x})
        print('  integral transverse direction', {i: int(x) for i, x in enumerate(epsilon) if x})
    print('Universal Jacobi/globality, rank-three decomposition, nonseparable Pfaffian, '
          'and rational transverse kernel section: PASS')


def exceptional_membership():
    """Both full h=-1,-2 boundary families, including all zero parameters."""
    u, v, z, f = s.symbols('u v z f')
    for h in (-1, -2):
        boundary = general.six([a, 0, a*(a+h), z+(a-h)*c,
                                u+v*c-2*d+b*(a+2*h), z+h*h*c])
        base.zero(base.jacobi(boundary))
        general.globality(boundary, (u, v, z))
        phi = s.Matrix([a, b/(v*z), c/z, (d-u/2)/(v*z)])
        inverse = {a: a, b: v*z*b, c: z*c, d: v*z*d+u/2}
        jac = phi.jacobian(base.coords)
        moved = (v*z*jac*boundary*jac.T).subs(inverse, simultaneous=True)
        normal = boundary.subs({u: 0, v: 1, z: 1})
        base.zero((moved-normal).applyfunc(s.cancel))
        if h == -2:
            base.zero(normal-family().subs(e, 0))
        else:
            # This is an actual polynomial Poisson pencil, not just a tangent.
            bridge = normal+f*general.six([s.Rational(1, 3), 1-a, 0, b+d, 0, d])
            base.zero(base.jacobi(bridge))
            general.globality(bridge, (f,))
            change = s.Matrix([1+c+f*d, d, a, b])
            inverse = {a: c, b: d, c: a-1-f*b, d: b}
            jac = change.jacobian(base.coords)
            moved = (jac*bridge*jac.T).subs(inverse, simultaneous=True).applyfunc(s.expand)
            assert moved[0, 1] == a
            N = s.Matrix([[-f, f, 0], [-f, f, 0], [f, 1, 0]])
            M = general.projective(q0=f*(f+2), q1=f)
            base.zero(s.Matrix([moved[0, 2], moved[0, 3]]).subs(a, 0)
                      -general.field(N+b*M))
            base.zero(N**3)
            base.zero([(N**2)[2, 0]+f*(f+1)])
    print('All-parameter exceptional families, generic orbit normalization, '
          'h=-2 specialization and h=-1 actual regular-boundary deformation: PASS')
    print('All special parameter values use the geometric closedness argument in the manuscript.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    args = parser.parse_args()
    certify(args.certificates)
    exceptional_membership()
    print('Mixed-Pfaffian general doubles and the two exceptional boundary memberships: PASS')


if __name__ == '__main__':
    main()
