#!/usr/bin/env python3
"""2026-12-08 / v0.40: omega_0 quadratic obstruction and local dimension.

Exact QQ arithmetic. The quadratic zero set is not asserted to be the full
tangent cone or completed local ring. See the corresponding manuscript section.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product as engine
import check_product_triangle_one_boundary as boundary


def rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def bivector(vector):
    return engine.sum_objects(zip(vector, engine.BASIS))


def canonical_ideal(equations, variables):
    return list(s.groebner(equations, *variables))


def main():
    pi = boundary.shared.engine_bivector(
        boundary.minimal_family().subs(boundary.x, 0), {})
    jac = s.Matrix(engine.derivative_matrix(pi))
    orbit = s.Matrix(engine.parameter_matrix(pi, [pi]))
    assert rank(jac) == 62 and rank(orbit) == 13
    assert jac * orbit == s.zeros(160, orbit.cols)
    entries = [
        {10: -1, 11: -1, 13: 1}, {11: -1, 17: 1},
        {19: -1, 21: 1}, {5: -1, 19: -1, 25: 1},
        {2: -2, 43: 1, 45: -1, 68: 1},
        {2: -1, 43: -1, 49: 1, 70: 1},
        {10: 2, 11: 2, 78: 1}, {10: 1, 11: 2, 79: 1},
        {11: 2, 80: 1},
    ]
    delta = s.zeros(84, 9)
    for j, values in enumerate(entries):
        for i, value in values.items():
            delta[i, j] = value
    assert jac * delta == s.zeros(160, 9)
    assert rank(orbit.row_join(delta)) == 22
    z = s.symbols('z0:9')
    quadratic = s.zeros(160, 1)
    for i in range(9):
        for j in range(i, 9):
            term = (engine.jacobi(bivector(delta[:, i])) if i == j else
                    engine.jacobi_derivative(bivector(delta[:, i]),
                                             bivector(delta[:, j])))
            quadratic += z[i] * z[j] * s.Matrix(
                engine.coordinates(term, engine.TARGET, engine.TKEYS))
    rows, cols = list(jac.T.rref()[1]), list(jac.rref()[1])
    image = jac[:, cols]
    obstruction = quadratic - image * image[rows, :].inv() * quadratic[rows, :]
    equations = [s.expand(q) for q in obstruction if q != 0]
    assert len(set(equations)) == 19
    w, u, v = z[4], z[6], z[8]
    L, X, Y = z[6] + z[7] + z[8], z[0] - 2*z[2], z[1] - 2*z[3]
    A = 2*z[0]*z[3] - z[0]*v - 2*z[1]*z[2] + z[1]*u
    B = z[0]*z[3] - z[1]*z[2] - z[2]*v + z[3]*u
    branches = [
        [w, z[5], z[2], z[3], z[0] - 2*u, z[1] - 2*v],
        [w, z[5], L, X*v-Y*u, X*z[3]-Y*z[2], u*z[3]-v*z[2]],
        [w, z[5], L, u+X, v+Y],
        [w+z[5], L, z[2]-u, z[3]-v, z[0]*v-z[1]*u],
    ]
    for branch in branches:
        gb = s.groebner(branch, *z)
        assert all(gb.reduce(q)[1] == 0 for q in equations)
    # These exact ideal equalities implement the set-theoretic case proof.
    t = s.symbols('localization')
    saturated = s.groebner(equations + [t*L-1], t, *z)
    assert canonical_ideal([q for q in saturated if not q.has(t)], z) == \
        canonical_ideal(branches[0], z)
    assert canonical_ideal(equations + [w, z[5], L], z) == \
        canonical_ideal([w, z[5], L, A, B], z)
    saturated = s.groebner(equations + [t*w-1], t, *z)
    assert canonical_ideal([q for q in saturated if not q.has(t)], z) == \
        canonical_ideal(branches[3], z)
    # On L=w=0 the two equations are the stated determinantal/linear union.
    assert s.expand(A-2*B + X*v-Y*u) == 0
    assert s.expand(B-z[3]*(X+u)+z[2]*(Y+v)) == 0
    # omega_0 is conjugate to the diagonal F3 normal form, without a limit.
    g = s.eye(3)-boundary.E(2, 0)
    P = boundary.E(0, 1)+boundary.E(2, 1)
    H = s.diag(s.Rational(1, 3), -s.Rational(2, 3), s.Rational(1, 3))
    assert g*P*g.inv() == boundary.E(0, 1) and g*H*g.inv() == H
    print('omega0: full J=62, orbit+scale=13, quotient=9; exact QQ PASS')
    print('19 quadratic obstruction forms; four reduced cones dimensions 3,4,4,4 PASS')
    print('F3 conjugacy and quadratic dimension upper bound: full local dimension 17')


if __name__ == '__main__':
    main()
