"""Constant horizontal line, tangent source, and determinant valuation zero.

2026-12-07 / v0.33.  Exhaust the nonconstant metrics of degree at most three.
The surviving degree-two orbit defines two new 15-dimensional components,
with generic transverse double structure.  Exact identities and four
mod-101 minors certify the one-dimensional transverse quadratic obstruction.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_order_two_pencil_tangent as base
import check_product as engine

a, b, c, d = base.coords
f = base.f
Y = s.Matrix([1, c, d])


def zero(values):
    assert all(s.cancel(q) == 0 for q in values)


def same_ideal(left, right, variables):
    assert list(base.gb(left, variables)) == list(base.gb(right, variables))


def constant_lower_row_exclusion():
    """The polynomial degree bound here is the proven e <= 3 bound."""
    coeff = s.symbols('g0:8')
    pair = s.Matrix([sum(z*row[i] for z, row in zip(coeff, base.source)) for i in range(2)])
    divergence = s.diff(pair[0], a)+s.diff(pair[1], b)
    assert s.expand(divergence-coeff[0]-coeff[1]-3*a*coeff[6]-3*b*coeff[7]) == 0
    mon3 = [a**i*b**j for i in range(4) for j in range(4-i)]
    mon2 = [a**i*b**j for i in range(3) for j in range(3-i)]
    bb, pp = s.symbols('B0:10'), s.symbols('P0:6')
    B = sum(z*mon for z, mon in zip(bb, mon3))
    P = sum(z*mon for z, mon in zip(pp, mon2))
    solution = next(iter(s.linsolve(base.coeffs([f*B-P]), list(bb)+list(pp))))
    assert all(value == 0 for value in solution[1:10])
    aa = s.symbols('A0:10')
    A = sum(z*mon for z, mon in zip(aa, mon3))
    numerator = s.Matrix([-(f*s.diff(A, b)+2*A)/2,
                          (f*s.diff(A, a)-4*a*A)/2])
    solution = next(iter(s.linsolve(base.coeffs(numerator-pair), list(aa)+list(coeff))))
    assert all(value == 0 for value in solution[1:10])
    # Metric identities underlying the two numerator formulas.
    Aq, Bq, al, de, ep, th = s.symbols('Aq Bq alpha delta epsilon theta')
    Q = s.Matrix([[Aq, Bq, 1], [Bq, 1, 0], [1, 0, 0]])
    O = s.Matrix([[-th, 0, 0], [al, 0, 0], [de, ep, th]])
    wanted = s.Matrix([[-2*Aq*th+2*Bq*al+2*de, -Bq*th+al+ep, 0],
                       [-Bq*th+al+ep, 0, 0], [0, 0, 0]])
    zero(O.T*Q+Q*O-wanted)
    print('Constant lower row: closed global forms, B constant, A constant: PASS')


def all_moving_lower_rows():
    ell = s.Matrix([[1, 0, 0]])
    saved = None
    for name, h in [('a', a), ('b', b)]:
        row = s.Matrix([[1, h]])
        equations = base.coeffs(list(ell*base.U-ell)+list(ell*base.V-2*a*ell)
            + list(row*base.V[1:3, 1:3]-f*row.diff(a))
            + list(row*base.U[1:3, 1:3]+f*row.diff(b)))
        solution = s.linsolve(equations, base.xs)
        if name == 'b':
            assert solution == s.EmptySet
            print('Moving lower row (1,b): full 64-coefficient linear system is inconsistent: PASS')
            continue
        values = next(iter(solution))
        free = sorted(set().union(*(q.free_symbols for q in values)), key=str)
        assert len(free) == 16
        rule = dict(zip(base.xs, values))
        U = base.U.subs(rule, simultaneous=True).applyfunc(s.expand)
        V = base.V.subs(rule, simultaneous=True).applyfunc(s.expand)
        flat = base.coeffs(f*(U.diff(a)+V.diff(b))+2*a*U-V+V*U-U*V)
        m = base.xs
        expected = [m[10]+2*m[2]+m[43], m[11]+2*m[34]/3, m[18]+m[27],
                    m[19]-m[2]-m[43], m[3]-m[34]/3, m[35],
                    m[50], m[51], m[58], m[59]]
        same_ideal(flat, expected, free)
        flat_values = next(iter(s.linsolve(expected, free)))
        rule = dict(zip(free, flat_values))
        U = U.subs(rule, simultaneous=True).applyfunc(s.expand)
        V = V.subs(rule, simultaneous=True).applyfunc(s.expand)
        A, B, C, D, E, F = [m[i] for i in (2, 26, 27, 34, 42, 43)]
        P, Q = A*a+D*b-C, E*a-(2*A+F)*b+B
        R, S = D*a/3+A+F, F*a-2*D*b/3+C
        zero(U-s.Matrix([[1, 0, 0], [P, 0, a], [R, 0, -1]]))
        zero(V-s.Matrix([[2*a, 0, 0], [Q, -a, b], [S, 1, -a]]))
        jacobi = base.coeffs(base.jacobi(base.bivector(U, V)), base.coords)
        pure = 2*(d-F/3)**2
        expected = [base.bs[i]-s.Poly(pure, c, d).coeff_monomial(mon)
                    for i, mon in enumerate(base.monomials)]
        expected += [A+F/3, C+E/3, D]
        same_ideal(jacobi, expected, list(base.bs)+[A, B, C, D, E, F])
        rule = {A:-F/3, C:-E/3, D:0}
        U = U.subs(rule, simultaneous=True)
        V = V.subs(rule, simultaneous=True)
        pi = base.bivector(U, V, pure)
        # Translate c,d to remove E,F, preserving all six coefficients exactly.
        translated = pi.subs({c:c+E/3, d:d+F/3}, simultaneous=True)
        U0 = s.Matrix([[1, 0, 0], [0, 0, a], [0, 0, -1]])
        V0 = s.Matrix([[2*a, 0, 0], [B, -a, b], [0, 1, -a]])
        normal = base.bivector(U0, V0, 2*d*d)
        zero(translated-normal)
        zero(base.jacobi(normal))
        phi = f*normal[2, 3]-normal[0, 2]*normal[1, 3]+normal[0, 3]*normal[1, 2]
        zero([phi-(c+a*d)**2+2*B*d])
        metric = s.Matrix([[0, 0, -B], [0, 1, a], [-B, a, a*a]])
        zero([metric.det()+B*B])
        assert metric[1, 1] == 1 and s.Poly(metric[2, 2], a, b).total_degree() == 2
        scaling = s.diag(1, 1, 1/B, 1/B)
        zero((scaling*normal*scaling.T).subs({c:B*c, d:B*d}, simultaneous=True)
             - normal.subs(B, 1))
        saved = normal.subs(B, 1)
        print('Moving lower row (1,a): exact flat and Jacobi ideals; one nondegenerate degree-two orbit: PASS')
    return saved


def frame_and_support(pi):
    U = s.Matrix([[1, 0, 0], [0, 0, a], [0, 0, -1]])
    V = s.Matrix([[2*a, 0, 0], [1, -a, b], [0, 1, -a]])
    Q = s.Matrix([[0, 0, -1], [0, 1, a], [-1, a, a*a]])
    N = s.Matrix([[1, 0, 0], [a, f, a*f], [-a*a/2, -a*f, -b*f]])
    zero([N.det()+f**3])
    zero(f*N.diff(a)-N*(V+s.diff(f, a)*s.eye(3)))
    zero(f*N.diff(b)-N*(-U+s.diff(f, b)*s.eye(3)))
    z = N*Y
    zero([z[0]-1, z[1]*z[1]+2*z[0]*z[2]-f*f*(Y.T*Q*Y)[0]])
    assert (V-2*a*U).subs(b, a*a)[1, 0] == 1
    assert Q.det() == -1
    zero([Q.adjugate()[0, 0]])
    scale = s.symbols('scale', nonzero=True)
    differential = s.diag(scale, scale**2, scale**(-1), scale**(-2))
    inverse = {a:a/scale, b:b/scale**2, c:scale*c, d:scale**2*d}
    zero((differential*pi*differential.T).subs(inverse, simultaneous=True)-scale*pi)
    print('Rational frame, tangent conic, nonlog boundary, and scalar orbit identity: PASS')


def dictionary(matrix):
    return {ij: {exponent:int(value) for exponent, value in s.Poly(s.expand(matrix[ij]), *base.coords).terms()
                 if value} for ij in engine.PAIRS if matrix[ij] != 0}


def double_component_certificates(pi):
    point = dictionary(pi)
    coefficients = engine.coordinates(point)
    assert not engine.jacobi(point)
    assert s.Matrix(8, 8, coefficients[10:74]).rank() == 4
    delta = s.zeros(4)
    delta_values = (-16*b*b, -3*a+48*b*c, -16*a*c+48*b*d-14,
                    33*b, -27*a-16*b*c, 32*c*c)
    for (i, j), value in zip(engine.PAIRS, delta_values):
        delta[i, j], delta[j, i] = value, -value
    delta_point = dictionary(delta)
    delta_coordinates = s.Matrix(engine.coordinates(delta_point))
    assert not engine.jacobi_derivative(point, delta_point)
    J = s.Matrix(engine.derivative_matrix(point))
    G = s.Matrix(engine.parameter_matrix(point, []))
    extended = G.row_join(delta_coordinates)
    assert J*extended == s.zeros(160, 17)
    stabilizer = s.Matrix([0, 0, -1, 0, 0, -2, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0])
    assert G*stabilizer == s.zeros(84, 1)
    obstruction = s.Matrix(engine.coordinates(engine.jacobi(delta_point), engine.TARGET, engine.TKEYS))
    wanted = {18:-1008, 43:1008, 84:1104, 94:816, 100:-42, 121:1728, 130:972}
    assert {i:int(value) for i, value in enumerate(obstruction) if value} == wanted
    augmented = J.row_join(obstruction)
    for name, matrix, rank, minor in [('J', J, 68, 91), ('G', G, 15, 4),
                                      ('G plus Delta', extended, 16, 37),
                                      ('J plus quadratic obstruction', augmented, 69, 10)]:
        values = [[int(value) for value in row] for row in matrix.tolist()]
        certificate = engine.rank_certificate(values)
        assert certificate[0] == rank and certificate[3] == minor
        rows, columns = certificate[1], certificate[2]
        assert engine.det_mod([[values[i][j] for j in columns] for i in rows]) == minor
        assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank
        print(name+': exact QQ rank '+str(rank)+'; nonzero minor mod 101 = '+str(minor)+': PASS')
    print('Integer J[G|Delta]=0, orbit stabilizer, and nonzero transverse quadratic obstruction: PASS')


def main():
    constant_lower_row_exclusion()
    pi = all_moving_lower_rows()
    frame_and_support(pi)
    double_component_certificates(pi)
    print('PASS: e=2 is one orbit, e=1,3 are empty; the formal double structure follows from the proved transverse-slice argument.')


if __name__ == '__main__':
    main()
