"""Two mixed-rank-five components and full ordinary crossings at O-boundaries.

2026-12-07 / v0.39. Exact QQ ranks, polynomial Jacobi identities, and
actual nodal families. The formal-local conclusion also uses the proof.
"""
from argparse import ArgumentParser

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as engine
import check_product_triangle_one_boundary as old

a, b, c, d = old.shared.COORDS
u, v, q, lam = s.symbols('u v q lambda')


def transverse(value):
    delta = s.zeros(4)
    delta[1, 3] = a+2*c if value == s.Rational(1, 2) else c
    delta[3, 1] = -delta[1, 3]
    return delta


def nodal_family(value):
    return 6*old.minimal_family().subs(old.x, value+u)+v*transverse(value)


def dictionary(matrix):
    return old.shared.engine_bivector(matrix, {})


def rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def certificate(name, matrix, expected, minor, show):
    matrix = s.Matrix(matrix)
    cert = engine.rank_certificate(matrix.tolist())
    assert rank(matrix) == expected and cert[0] == expected and cert[3] == minor
    print(name, 'QQ rank', expected, 'minor', minor, 'mod101 PASS', flush=True)
    if show:
        print(' rows:', cert[1], '\n columns:', cert[2], flush=True)


def identities():
    for value, expected in [
        (s.Rational(1, 2), [0, 12*a*(a+c)*u*v, 0, -12*c*(a+c)*u*v]),
        (s.Integer(1), [0, 6*a*c*u*v, 0, -6*c*c*u*v]),
    ]:
        family = nodal_family(value)
        assert all(s.expand(x-y) == 0 for x, y in zip(old.base.jacobi(family), expected))
        # The whole affine plane is global; only uv=0 is Poisson.
        for i in range(2):
            for j in range(2):
                dictionary(family.applyfunc(lambda z: s.expand(z).coeff(u, i).coeff(v, j)))
        pencil = family.subs({u: 0, v: q})
        moved = old.push(pencil, (a, lam*b, c, d), (a, b/lam, c, d))
        assert all(s.cancel(x) == 0 for x in moved-pencil.subs(q, lam*q))
        assert all(z == 0 for z in old.base.jacobi(pencil))
    mixed_five = nodal_family(s.Rational(1, 2)).subs({u: 0, v: q})
    pf = 3*c*(a*a*q+6*a*b*d+4*a*c*q+12*b*c*d-12*b*c+4*c*c*q)
    assert s.expand(old.pfaffian(mixed_five)-pf) == 0
    # For the second crossing, nonzero q gives the common-kernel component.
    sigma = old.minimal_family().subs(old.x, 1)+transverse(s.Integer(1))
    normalized = old.push(nodal_family(s.Integer(1)).subs({u: 0, v: q})/6,
                          (a, 6*b/q, c, d), (a, q*b/6, c, d))
    assert all(s.cancel(z) == 0 for z in normalized-sigma)
    print('Actual uv=0 families, global84, all-q pencils, constant normalization PASS', flush=True)


def component(show):
    pi = nodal_family(s.Rational(1, 2)).subs({u: 0, v: 1})
    point = dictionary(pi)
    J = s.Matrix(engine.derivative_matrix(point))
    D = s.Matrix(engine.parameter_matrix(point, [point]))
    assert J*D == s.zeros(160, 17)
    certificate('P_x triangle full Jacobi', J, 68, 86, show)
    certificate('P_x triangle actual G+scale', D, 16, 81, show)
    assert rank(engine.parameter_matrix(point, [])) == 15
    mixed = s.Matrix(8, 8, engine.coordinates(point)[10:74])
    certificate('P_x triangle mixed', mixed, 5, 28, show)
    left, right = [0, 1, 2, 3, 5], [0, 1, 3, 5, 6]
    assert all(mixed[i, j] == 0 for i in range(8) for j in range(8)
               if i not in left or j not in right)
    assert mixed.extract(left, right).det() != 0
    assert old.pfaffian(pi).subs({a: 0, b: 0, c: 1, d: 0}) == 12
    assert pi[0, 1] == 6*a*b and pi[2, 3] == -3*c*d
    print('Mixed-five orbit component: QQ68/16, dense orbit, both triangular pure curves PASS', flush=True)


def crossings(show):
    for value, minors in [(s.Rational(1, 2), (80, 75, 41, 51)),
                          (s.Integer(1), (61, 77, 97, 38))]:
        family = nodal_family(value)
        point = dictionary(family.subs({u: 0, v: 0}))
        du = dictionary(family.diff(u))
        dv = dictionary(family.diff(v))
        J = s.Matrix(engine.derivative_matrix(point))
        D = s.Matrix(engine.parameter_matrix(point, [point, du, dv]))
        D0 = s.Matrix(engine.parameter_matrix(point, [point]))
        obstruction = s.Matrix(engine.coordinates(
            engine.jacobi_derivative(du, dv), engine.TARGET, engine.TKEYS))
        assert J*D == s.zeros(160, 19)
        assert rank(engine.parameter_matrix(point, [])) == 14
        for name, matrix, expected, minor in zip(
                ['J', 'nodal tangent', 'orbit+scale', 'J plus obstruction'],
                [J, D, D0, J.row_join(obstruction)], [67, 17, 15, 68], minors):
            certificate(f'O crossing {value} {name}', matrix, expected, minor, show)
    print('Two full ordinary-crossing inputs: tangent isomorphism and nonzero mixed obstruction PASS', flush=True)


def main(show=False):
    identities()
    component(show)
    crossings(show)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
