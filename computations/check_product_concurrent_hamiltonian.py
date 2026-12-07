"""Two 19-dimensional components with a generic transverse double structure.

2026-12-07 / v0.35. The 15-parameter linear family is kept symbolic.
The proof of the smooth 19-dimensional swept family and its full local
ring is in product_concurrent_hamiltonian.tex. All ranks below are
checked over QQ, in addition to explicit nonzero minors modulo 101.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product as engine
import check_product_order_two_pencil_tangent as base

a, b, c, d = base.coords


def skew(values):
    out = s.zeros(4)
    for (i, j), value in zip(engine.PAIRS, values):
        out[i, j], out[j, i] = value, -value
    return out


def dictionary(values):
    out = {}
    for ij, value in zip(engine.PAIRS, values):
        poly = {exponent: int(coefficient)
                for exponent, coefficient in s.Poly(s.expand(value), a, b, c, d).terms()
                if coefficient}
        assert all(coefficient.is_Integer
                   for coefficient in s.Poly(s.expand(value), a, b, c, d).coeffs())
        if poly:
            out[ij] = poly
    return out


def affine_hamiltonian(z):
    return s.Matrix([z[0]+z[2]*c+z[3]*d,
                     z[1]+z[4]*c-z[2]*d])


def universal_family():
    q = s.symbols('q0:4')
    x, y = s.symbols('x0:5'), s.symbols('y0:5')
    beta, t = s.symbols('beta t')
    P = sum(q[i]*a**i for i in range(4))
    X, Y = affine_hamiltonian(x), affine_hamiltonian(y)
    bracket = Y.jacobian([c, d])*X-X.jacobian([c, d])*Y
    Z = (P-a*s.diff(P, a)/3)*Y-s.diff(P, a)*X/3
    F = s.expand(P*s.diff(P, a, 2)/2-s.diff(P, a)**2/3)
    assert s.Poly(F, a).degree() <= 2
    assert all(s.Poly(z, a).degree() <= 2 for z in Z)
    values = [P, s.S.Zero, s.S.Zero, *(X+a*Y), beta]
    normal = [-b*F, *Z, *(b*(Z.diff(a)/2+bracket)),
              -s.det(s.Matrix.hstack(X, Y))]
    equations = base.jacobi(skew(values)+t*skew(normal))
    assert all(s.expand(z).coeff(t, 0) == 0 and
               s.expand(z).coeff(t, 1) == 0 for z in equations)
    print('All 15 parameters: Jacobi(pi)=0 and [pi,epsilon]=0, including the nonzero pure target: PASS')
    rule = {q[0]: 0, q[1]: -1, q[2]: 1, q[3]: 0, beta: 1,
            x[0]: 0, x[1]: 0, x[2]: 0, x[3]: 1, x[4]: 2,
            y[0]: 1, y[1]: 0, y[2]: 1, y[3]: 1, y[4]: 1}
    point = [s.expand(z.subs(rule)) for z in values]
    epsilon = [s.expand(3*z.subs(rule)) for z in normal]
    expected = [a*(a-1), 0, 0, d+a*(c+d+1), 2*c+a*(c-d), 1]
    assert all(s.expand(left-right) == 0 for left, right in zip(point, expected))
    assert s.expand(point[0]*point[5]-point[1]*point[4]+point[2]*point[3]-a*(a-1)) == 0
    assert s.Poly(epsilon[5], c, d).total_degree() == 2
    print('Representative has rank four, mixed rank two, and a transverse nonzero quadratic pure-target variation: PASS')
    return dictionary(point), dictionary(epsilon)


def certificates(point, epsilon):
    parameters = [dictionary([a**i, 0, 0, 0, 0, 0]) for i in range(4)]
    parameters.append(dictionary([0, 0, 0, 0, 0, 1]))
    for h in (1, a):
        for P, Q in ((1, 0), (0, 1), (c, -d), (d, 0), (0, c)):
            parameters.append(dictionary([0, 0, 0, h*P, h*Q, 0]))
    assert len(parameters) == 15 and not engine.jacobi(point)
    mixed = s.Matrix(8, 8, engine.coordinates(point)[10:74])
    assert mixed.rank() == 2
    J = s.Matrix(engine.derivative_matrix(point))
    D = s.Matrix(engine.parameter_matrix(point, parameters))
    extra = s.Matrix(engine.coordinates(epsilon))
    obstruction = s.Matrix(engine.coordinates(engine.jacobi(epsilon), engine.TARGET, engine.TKEYS))
    assert J*D == s.zeros(160, 31) and J*extra == s.zeros(160, 1)
    for name, matrix, expected_rank, expected_minor in (
            ('Jacobi', J, 64, 13),
            ('Actual family', D, 19, 4),
            ('Family plus normal', D.row_join(extra), 20, 89),
            ('Jacobi plus quadratic obstruction', J.row_join(obstruction), 65, 9)):
        integer = matrix.tolist()
        rank, rows, columns, minor = engine.rank_certificate(integer)
        assert rank == expected_rank and minor == expected_minor
        assert engine.det_mod([[integer[i][j] for j in columns] for i in rows]) == minor
        assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank
        print(f'{name}: exact QQ rank {rank}, nonzero minor {minor} mod 101: PASS')
    print('Integer inclusions and a nonzero obstruction normal to the whole 19-dimensional family: PASS')


def main():
    point, epsilon = universal_family()
    certificates(point, epsilon)
    print('PASS: the manuscript deduces two distinct components and the generic full local ring C[[t1,...,t19,z]]/(z^2).')


if __name__ == '__main__':
    main()
