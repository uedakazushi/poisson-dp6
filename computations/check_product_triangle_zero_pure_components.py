"""2026-12-08 / v0.47: four smooth triangle/zero-pure components.

The two universal Poisson families deform the remaining proportional
highest-coefficient inputs rho and chi.  Their full Jacobi tangents have
dimension 16, matched by actual family-and-group directions.  Globality,
mixed-rank upper bounds, and all identities retain the parameters.
Component membership and distinctness use the manuscript's geometry.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_log_general as general

base, regular, engine = general.base, general.regular, general.engine
a, b, c, d = base.coords
u, v, t = s.symbols('u v t')


def correction():
    return general.six([0, -a*b*c*d, -a*b*d*d,
                        -b*b*c*d, -b*b*d*d, 0])


def rho_family():
    rho = general.six([a, u*a*c, a*b, 0, b*b-2*d, 0])
    delta = general.six([a*b*b, a*b*c, 0, b*b*c-2*c*d, -2*d*d, 0])
    return rho+t*delta+t*t*correction()


def chi_family():
    h = 2/(v-1)
    m = v*(3*v+1)/(v-1)
    chi = general.six([a, a, a*(v*c+b), 0, b*b-h*v*b*c+h*d, 0])
    delta = general.six([-(v-1)*a*b*b, a*b*c-m*a*c*c+a*d,
                         -m*a*c*d, b*b*c-h*v*b*c*c+h*c*d,
                         -h*v*b*c*d+h*d*d, 0])
    return chi+t*delta+t*t*correction()


def exact_rank(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank()


def integer_columns(matrix):
    result = matrix.copy()
    for j in range(matrix.cols):
        result[:, j] *= s.ilcm(*[s.denom(x) for x in matrix[:, j]])
    return [[int(x) for x in row] for row in result.tolist()]


def mixed_degeneracy_factors():
    x0, x1, x2, y0, y1, y2 = s.symbols('x0 x1 x2 y0 y1 y2')
    F3 = x2*x2*(t*y2-y0)+2*x0*x0*y2
    F4 = (v-1)*x2*x2*(t*y2-y0)+2*v*x0*x2*y1-2*x0*x0*y2
    for F in (F3, F4):
        coefficients = [s.diff(F, y) for y in (y0, y1, y2)]
        assert s.gcd_list(coefficients) == 1
        base.zero([F.subs({x0: 0, x2: 0})]+[
            s.diff(F, z).subs({x0: 0, x2: 0})
            for z in (x0, x1, x2, y0, y1, y2)])
    local_variables = (x0, x2, y1, y2)
    for F, expected in ((F3, -x2*x2), (F4, -(v-1)*x2*x2)):
        quadratic = sum(coefficient*s.prod(z**power for z, power in zip(local_variables, monomial))
                        for monomial, coefficient in s.Poly(F.subs(y0, 1), *local_variables).terms()
                        if sum(monomial) == 2)
        assert s.expand(quadratic-expected) == 0
    rule = {a: x1/x0, b: x2/x0, c: y1/y0, d: y2/y0}
    q4 = (y0+t*y2)**2-4*v*v*t*y1*y1/(v-1)
    for pi, wanted in ((rho_family(), u*x1*y1*(y0+t*y2)*F3),
                       (chi_family(), x1*q4*F4/(v-1))):
        pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
        assert s.cancel(x0**3*y0**3*pf.subs(rule, simultaneous=True)-wanted) == 0
    print('Bihomogeneous (2,1) primitive factors and their singular locus: PASS')


def certify(name, pi, parameter, expected_mixed, minors, show=False):
    base.zero([s.cancel(q) for q in base.jacobi(pi)])
    # Multiplying by v-1 clears all parameter denominators on the chi chart.
    polynomial = pi if name == 'rho' else ((v-1)*pi).applyfunc(s.cancel)
    general.globality(polynomial, (parameter, t))
    coordinates = engine.coordinates(regular.dictionary(pi))
    mixed = s.Matrix(8, 8, coordinates[10:74])
    assert DomainMatrix.from_Matrix(mixed).to_field().rank() == expected_mixed
    assert pi[2, 3] == 0
    pf = s.factor(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])
    if name == 'rho':
        wanted = u*a*c*(1+t*d)*(b*b*(t*d-1)+2*d)
        assert s.expand(pi[0, 1]-a*(1+t*b*b)) == 0
    else:
        wanted = a*((1+t*d)**2-4*v*v*t*c*c/(v-1))*(
            b*b*(t*d-1)+2*v*b*c/(v-1)-2*d/(v-1))
        assert s.expand(pi[0, 1]-a*(1-(v-1)*t*b*b)) == 0
    assert s.cancel(pf-wanted) == 0
    rule = {parameter: 3, t: 1}
    assert s.cancel(pf.subs(rule)) != 0
    point = regular.dictionary(pi.subs(rule))
    J = s.Matrix(engine.derivative_matrix(point))
    G = s.Matrix(engine.parameter_matrix(point, []))
    D = s.Matrix(engine.parameter_matrix(point, [point,
        regular.dictionary(pi.diff(t).subs(rule)),
        regular.dictionary(pi.diff(parameter).subs(rule))]))
    assert J*D == s.zeros(160, 19)
    assert s.Matrix(8, 8, engine.coordinates(point)[10:74]).rank() == expected_mixed
    for label, matrix, expected, minor in zip(
            ('J', 'G', 'D'), (J, G, D), (68, 14, 16), minors):
        assert exact_rank(matrix) == expected
        values = integer_columns(matrix)
        rank, rows, columns, determinant = engine.rank_certificate(values)
        assert rank == expected and determinant == minor
        assert engine.det_mod([[values[i][j] for j in columns] for i in rows]) == minor
        print(f'{name} {label}: exact QQ rank {rank}; nonzero minor mod 101 = {minor}: PASS')
        if show:
            print('  rows', rows)
            print('  columns', columns)
    # Factor exchange is an actual global automorphism; retain all coefficients.
    permutation = (2, 3, 0, 1)
    exchanged = polynomial.subs({a: c, b: d, c: a, d: b}, simultaneous=True).extract(
        permutation, permutation)
    base.zero(base.jacobi(exchanged))
    general.globality(exchanged, (parameter, t))
    print(f'{name}: universal Jacobi/globality, mixed rank {expected_mixed}, '
          'Pfaffian, full family tangent, and factor exchange: PASS')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    args = parser.parse_args()
    certify('rho', rho_family(), u, 3, (23, 34, 35), args.certificates)
    certify('chi', chi_family(), v, 4, (13, 94, 17), args.certificates)
    mixed_degeneracy_factors()
    print('Four smooth 16-dimensional components and boundary membership: '
          'exact certificates PASS; geometric distinctness is proved in the manuscript.')


if __name__ == '__main__':
    main()
