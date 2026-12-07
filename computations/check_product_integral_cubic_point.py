"""Exact obstruction for the last cubic integral-residual developing map.

2026-12-07 / v0.30. Python 3 + SymPy.

The manuscript proves that a hypothetical degree-three developing matrix
would inject a two-dimensional constant kernel into the spaces computed here.
All coefficients of a quadratic column are retained, and the tangent
conditions are checked uniformly in every allowed normalization parameter.
No numerical specialization or assertion about a generic rank is used.
"""

import sympy as s


X0, X1, X2, p, q = s.symbols("X0 X1 X2 p q")
kappa, lam = s.symbols("kappa lam")
alpha, beta, z0, z1, z2 = variables = s.symbols("alpha beta z0 z1 z2")
y0, y1, y2 = y = s.symbols("y0 y1 y2")


def zero(expression):
    assert s.expand(expression) == 0


def zero_matrix(matrix):
    for entry in matrix:
        zero(entry)


def substitute(expression, source, target):
    return expression.subs(dict(zip(source, target)), simultaneous=True)


def matrix_of_coefficients(expression, coordinates):
    equations = s.Poly(s.expand(expression), *coordinates).coeffs()
    matrix, rhs = s.linear_eq_to_matrix(equations, variables)
    zero_matrix(rhs)
    return matrix


def check_nodal():
    conic = X1 * X2 - X0**2
    parametrization = (p * q, p**2, q**2)
    u = s.Matrix([-(p**3 + q**3), p**2 * q, p * q**2])
    cubic = y0 * y1 * y2 + y1**3 + y2**3
    tangent = s.Matrix([[p**2 * q**2, q * (2 * p**3 - q**3),
                         p * (-p**3 + 2 * q**3)]])
    zero(substitute(conic, (X0, X1, X2), parametrization))
    zero(substitute(cubic, y, u))
    gradient = s.Matrix([[substitute(s.diff(cubic, yi), y, u) for yi in y]])
    zero_matrix(gradient - p * q * tangent)
    zero_matrix(tangent * u)
    zero_matrix(tangent * u.diff(p))
    zero_matrix(tangent * u.diff(q))

    column = s.Matrix([
        -alpha * X1**2 - beta * X0 * X1 - alpha * X0 * X2
        - beta * X2**2 + z0 * conic,
        alpha * X0 * X1 + beta * X1 * X2 + z1 * conic,
        alpha * X1 * X2 + beta * X0 * X2 + z2 * conic,
    ])
    zero_matrix(substitute(column, (X0, X1, X2), parametrization)
                - u * (alpha * p + beta * q))
    line_column = column.subs(X0, 0)
    for sign, pq in ((1, (kappa * X1, X2)),
                     (-1, (kappa * X2, X1))):
        line_tangent = substitute(tangent, (p, q), pq)
        expression = s.cancel((line_tangent * line_column)[0] / (X1 * X2))
        assert s.denom(expression) == 1
        matrix = matrix_of_coefficients(expression, (X1, X2))
        assert matrix.shape == (5, 5)
        determinant = s.factor(matrix.det())
        zero(determinant + sign * kappa**10)
        # kappa != 0 is exactly the nonconstant degree-one map condition.
        print(f"Nodal orientation {sign:+}: all five coefficients; "
              f"determinant {determinant}; zero-dimensional solution space: PASS")


def check_cuspidal():
    conic = X0 * X2 - X1**2
    parametrization = (q**2, p * q, p**2)
    u = s.Matrix([p * q**2, q**3, p**3])
    cubic = y0**3 - y1**2 * y2
    tangent = s.Matrix([[3 * p**2 * q, -2 * p**3, -q**3]])
    zero(substitute(conic, (X0, X1, X2), parametrization))
    zero(substitute(cubic, y, u))
    gradient = s.Matrix([[substitute(s.diff(cubic, yi), y, u) for yi in y]])
    zero_matrix(gradient - q**3 * tangent)
    zero_matrix(tangent * u)
    zero_matrix(tangent * u.diff(p))
    zero_matrix(tangent * u.diff(q))

    column = s.Matrix([
        alpha * X0 * X2 + beta * X0 * X1 + z0 * conic,
        alpha * X0 * X1 + beta * X0**2 + z1 * conic,
        alpha * X2**2 + beta * X1 * X2 + z2 * conic,
    ])
    zero_matrix(substitute(column, (X0, X1, X2), parametrization)
                - u * (alpha * p + beta * q))
    line_tangent = substitute(tangent, (p, q), (kappa * X2 + lam * X1, X1))
    expression = s.cancel((line_tangent * column.subs(X0, 0))[0] / X1**2)
    assert s.denom(expression) == 1
    matrix = matrix_of_coefficients(expression, (X2, X1))
    assert matrix.shape == (4, 5)
    minor = s.factor(matrix.extract(range(4), (0, 1, 3, 4)).det())
    zero(minor - 2 * kappa**3)
    generator = s.Matrix([-3 * kappa**2, -6 * kappa * lam, 1, 0, 3 * lam**2])
    zero_matrix(matrix * generator)
    # The third coordinate is 1, including lam=0. The indicated minor is
    # nonzero for every kappa!=0, so this spans the full kernel uniformly.
    assert generator[2] == 1
    print("Cuspidal case: all five coefficients; minor 2*kappa**3; "
          "explicit one-dimensional kernel for all lam and kappa!=0: PASS")


def check_right_factor():
    t = s.symbols("t")
    a0, a1, b0, b1, c0, c1 = s.symbols("a0 a1 b0 b1 c0 c1")
    right_column = s.Matrix([t*a0+t*t*a1, b0+t*b1, c0+t*c1])
    first_image = (s.diag(1, t, t*t) * right_column / t).applyfunc(s.cancel)
    zero_matrix(first_image.subs(t, 0) - s.Matrix([a0, b0, 0]))
    print("Smith (0,1,2): regular right factor retained in transverse "
          "tangent flag: PASS")


def check_projective_stabilizers():
    eta, z = s.symbols("eta z")
    # In span(p^3+q^3,p^2*q,p*q^2), the p^3 and q^3 coefficients coincide.
    node_pullback = (eta * p)**3 + q**3
    node_obstruction = s.Poly(node_pullback, p, q).coeff_monomial(p**3) \
        - s.Poly(node_pullback, p, q).coeff_monomial(q**3)
    zero(node_obstruction - (eta**3 - 1))
    # A translation preserving span(1,z,z^3) must have no z^2 coefficient.
    cusp_obstruction = s.Poly((z + eta)**3, z).coeff_monomial(z**2)
    zero(cusp_obstruction - 3 * eta)
    print("Embedding linear systems: nodal cube-root condition and "
          "cuspidal zero-translation condition: PASS")


if __name__ == "__main__":
    check_right_factor()
    check_nodal()
    check_cuspidal()
    check_projective_stabilizers()
    print("PASS: quadratic-column dimensions 0 and 1 are both less than "
          "the required constant-kernel dimension 2.")
