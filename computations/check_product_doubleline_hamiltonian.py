"""Two 17-dimensional components with a generic transverse double structure.

2026-12-08 / v0.42. The eleven-parameter family and its universal extra
tangent are kept symbolic. The smooth swept family and the passage from
these certificates to the full completed local ring are proved in
product_doubleline_hamiltonian.tex. No external inputs are needed.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product as engine
import check_product_order_two_pencil_tangent as base
import check_product_doubleline_regular as regular
from check_product_concurrent_hamiltonian import skew, dictionary

a, b, c, d = base.coords


def logarithmic_field(z):
    return s.Matrix([z[0]*c, z[1]+z[2]*c])


def global_coefficients(values, parameters):
    polynomials = [s.Poly(s.expand(v), *parameters) for v in values]
    monomials = set().union(*(set(p.monoms()) for p in polynomials))
    for monomial in monomials:
        matrix = skew([p.coeff_monomial(monomial) for p in polynomials])
        engine.coordinates(regular.dictionary(matrix))


def universal_family():
    q = s.symbols('q0:4')
    x, y = s.symbols('x0:3'), s.symbols('y0:3')
    beta, t = s.symbols('beta t')
    parameters = q+x+y+(beta,)
    P = sum(q[i]*a**i for i in range(4))
    X, Y = logarithmic_field(x), logarithmic_field(y)
    bracket = Y.jacobian([c, d])*X-X.jacobian([c, d])*Y
    Z = (P-a*s.diff(P, a)/3)*Y-s.diff(P, a)*X/3
    F = s.expand(P*s.diff(P, a, 2)/2-s.diff(P, a)**2/3)
    assert s.Poly(F, a).degree() <= 2
    assert all(s.Poly(z, a).degree() <= 2 for z in Z)
    values = [P, 0, 0, *(X+a*Y), beta*c]
    normal = [-b*F, *Z, *(b*(Z.diff(a)/2+bracket)),
              -s.det(s.Matrix.hstack(X, Y))]
    equations = base.jacobi(skew(values)+t*skew(normal))
    assert all(s.expand(z).coeff(t, 0) == 0 and
               s.expand(z).coeff(t, 1) == 0 for z in equations)
    global_coefficients(values, parameters)
    global_coefficients(normal, parameters)
    print('All 11 parameters: global Jacobi family and universal extra tangent: PASS', flush=True)
    rule = {q[0]: 1, q[1]: 1, q[2]: 0, q[3]: 1, beta: 1,
            x[0]: 1, x[1]: 0, x[2]: 0,
            y[0]: 0, y[1]: 1, y[2]: 1}
    point = [s.expand(s.sympify(z).subs(rule)) for z in values]
    epsilon = [s.expand(6*z.subs(rule)) for z in normal]
    expected = [a**3+a+1, 0, 0, c, a*(c+1), c]
    assert all(s.expand(u-v) == 0 for u, v in zip(point, expected))
    assert s.discriminant(a**3+a+1, a) == -31
    assert s.expand(point[0]*point[5]-point[1]*point[4]+point[2]*point[3]
                    -c*(a**3+a+1)) == 0
    print('Representative: first pure has three distinct concurrent lines, second a double line plus a line, rank4: PASS', flush=True)
    return dictionary(point), dictionary(epsilon)


def certificates(point, epsilon, show=False):
    parameters = [dictionary([a**i, 0, 0, 0, 0, 0]) for i in range(4)]
    parameters.append(dictionary([0, 0, 0, 0, 0, c]))
    for h in (1, a):
        for u, v in ((c, 0), (0, 1), (0, c)):
            parameters.append(dictionary([0, 0, 0, h*u, h*v, 0]))
    assert len(parameters) == 11 and not engine.jacobi(point)
    assert s.Matrix(8, 8, engine.coordinates(point)[10:74]).rank() == 2
    J = s.Matrix(engine.derivative_matrix(point))
    D = s.Matrix(engine.parameter_matrix(point, parameters))
    extra = s.Matrix(engine.coordinates(epsilon))
    obstruction = s.Matrix(engine.coordinates(engine.jacobi(epsilon), engine.TARGET, engine.TKEYS))
    assert J*D == s.zeros(160, 27) and J*extra == s.zeros(160, 1)
    for name, matrix, expected_rank, expected_minor in (
            ('Jacobi', J, 66, 50), ('Actual family', D, 17, 4),
            ('Family plus normal', D.row_join(extra), 18, 24),
            ('Jacobi plus quadratic obstruction', J.row_join(obstruction), 67, 37)):
        assert all(v.is_Integer for v in matrix)
        integer = [[int(v) for v in row] for row in matrix.tolist()]
        rank, rows, columns, minor = engine.rank_certificate(integer)
        assert rank == expected_rank and minor == expected_minor
        assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank
        assert engine.det_mod([[integer[i][j] for j in columns] for i in rows]) == minor
        print(f'{name}: exact QQ rank {rank}, minor {minor} mod101: PASS', flush=True)
        if show:
            print('rows:', rows, 'columns:', columns, flush=True)
    print('Generic full local ring deduced in the manuscript: C[[t1,...,t17,z]]/(z^2).', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    args = parser.parse_args()
    certificates(*universal_family(), show=args.certificates)
