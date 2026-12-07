"""Constant horizontal metric: exact identities for all four k=3 inputs.

2026-12-07 / v0.31. Python 3 + SymPy. The geometric proof excludes B=0
and applies the previously proved conic-log classification after factor swap.
This checker verifies the universal orthogonal wedge map, all four Jacobi
identities with independent source first jets, and the logarithmic test.
It does not replace the geometric support argument or claim to solve the
remaining six degree profiles.
"""
import itertools
import sympy as s


def zero(expressions):
    assert all(s.expand(value) == 0 for value in expressions)


def skew(u):
    return s.Matrix([[0, -u[2], u[1]],
                     [u[2], 0, -u[0]],
                     [-u[1], u[0], 0]])


def orthogonal_identities():
    y = s.Matrix(s.symbols('y0:3'))
    u = s.Matrix(s.symbols('u0:3'))
    v = s.Matrix(s.symbols('v0:3'))
    q = y.dot(y)
    U, V = skew(u), skew(v)
    zero(U.T+U)
    zero(V.T+V)
    zero(U*V-V*U-skew(u.cross(v)))
    zero([s.det(s.Matrix.hstack(y, U*y, V*y))
          - q*s.det(s.Matrix.hstack(y, u, v))])

    basis = [skew(s.eye(3)[:, i]) for i in range(3)]
    linear = [s.cancel(s.det(s.Matrix.hstack(y, basis[i]*y, basis[j]*y))/q)
              for i, j in itertools.combinations(range(3), 2)]
    assert linear == [y[2], -y[1], y[0]]
    coefficient_matrix = s.Matrix([[s.diff(h, t) for t in y] for h in linear])
    assert coefficient_matrix.det() == 1

    # If n lies in span(u,v), then n^2 belongs to the closure-equation ideal.
    n = u.cross(v)
    lam, mu = s.symbols('lambda mu')
    closure = n-lam*u-mu*v
    zero([n.dot(u), n.dot(v), n.dot(n)-n.dot(closure)])
    print('Orthogonal wedge isomorphism and tangent-line obstruction: PASS')


def full_jacobi_identities():
    c, d = s.symbols('c d')
    Y = s.Matrix([1, c, d])
    q = 1+c*c+d*d
    basis = [skew(s.eye(3)[:, i]) for i in range(3)]
    fields = []
    for M in basis:
        MY = M*Y
        fields.append(s.Matrix([MY[1]-c*MY[0], MY[2]-d*MY[0]]))

    def target_bracket(Z, W):
        return W.jacobian((c, d))*Z-Z.jacobian((c, d))*W

    pairs = list(itertools.combinations(range(3), 2))
    wedges = {ij: s.det(s.Matrix.hstack(fields[ij[0]], fields[ij[1]]))
              for ij in pairs}
    brackets = {ij: target_bracket(fields[ij[0]], fields[ij[1]]) for ij in pairs}
    zero([wedges[ij]-q*h for ij, h in zip(pairs, (d, -c, 1))])
    for (i, j), value in brackets.items():
        matrix_bracket = basis[i]*basis[j]-basis[j]*basis[i]
        MY = matrix_bracket*Y
        zero(value+s.Matrix([MY[1]-c*MY[0], MY[2]-d*MY[0]]))

    # Independent first jets include arbitrary global 8 x 3 mixed coefficients.
    F, Fa, Fb = s.symbols('F Fa Fb')
    A = s.symbols('A0:3')
    B = s.symbols('V0:3')
    Aa = s.symbols('Aa0:3')
    Ab = s.symbols('Ab0:3')
    Ba = s.symbols('Va0:3')
    Bb = s.symbols('Vb0:3')
    jet_variables = (F, *A, *B)
    derivatives = ((Fa, *Aa, *Ba), (Fb, *Ab, *Bb))

    def diff(value, direction):
        if direction >= 2:
            return s.diff(value, (c, d)[direction-2])
        return sum(s.diff(value, variable)*derivative
                   for variable, derivative in zip(jet_variables, derivatives[direction]))

    row = s.Matrix(1, 3, s.symbols('b0:3'))
    linear = (row*Y)[0]
    pure = q*linear
    U = sum((A[i]*fields[i] for i in range(3)), s.zeros(2, 1))
    V = sum((B[i]*fields[i] for i in range(3)), s.zeros(2, 1))
    pi = s.zeros(4)
    for (i, j), value in zip(itertools.combinations(range(4), 2), (F, *U, *V, pure)):
        pi[i, j], pi[j, i] = value, -value
    triples = list(itertools.combinations(range(4), 3))
    jacobi = [s.expand(sum(pi[i, r]*diff(pi[j, k], r)
                           + pi[j, r]*diff(pi[k, i], r)
                           + pi[k, r]*diff(pi[i, j], r)
                           for r in range(4)))
              for i, j, k in triples]

    # Bidegree (2,1): the quotient by the target support is the bracket obstruction.
    first = sum(((F*(Aa[i]+Bb[i])-Fa*A[i]-Fb*B[i])*fields[i]
                 for i in range(3)), s.zeros(2, 1))
    first += sum(((A[i]*B[j]-A[j]*B[i])*brackets[i, j]
                  for i, j in pairs), s.zeros(2, 1))

    # Bidegree (1,2): when the pure term is zero, wedge injectivity forces
    # all source brackets to vanish, without a generic-rank assumption.
    source_bracket_a = {(i, j): A[i]*Aa[j]+B[i]*Ab[j]-A[j]*Aa[i]-B[j]*Ab[i]
                        for i, j in pairs}
    source_bracket_b = {(i, j): A[i]*Ba[j]+B[i]*Bb[j]-A[j]*Ba[i]-B[j]*Bb[i]
                        for i, j in pairs}
    lie_pure = []
    for i, Z in enumerate(fields):
        value = Z[0]*s.diff(pure, c)+Z[1]*s.diff(pure, d)
        value -= pure*(s.diff(Z[0], c)+s.diff(Z[1], d))
        zero([value-q*(row*basis[i]*Y)[0]])
        lie_pure.append(value)
    second_a = sum(A[i]*lie_pure[i] for i in range(3))
    second_a += sum(source_bracket_a[ij]*wedges[ij] for ij in pairs)
    second_b = sum(B[i]*lie_pure[i] for i in range(3))
    second_b += sum(source_bracket_b[ij]*wedges[ij] for ij in pairs)
    zero([actual-expected for actual, expected in
          zip(jacobi, (*first, second_a, second_b))])
    print('All four Jacobi identities for arbitrary source first jets and B=q*b: PASS')

    # Pfaffian and the direct logarithmic criterion after exchanging the factors.
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    expected_pf = q*(F*linear-sum((A[i]*B[j]-A[j]*B[i])*h
                                  for (i, j), h in zip(pairs, (d, -c, 1))))
    zero([pf-expected_pf])
    for M, Z in zip(basis, fields):
        directional_q = Z[0]*s.diff(q, c)+Z[1]*s.diff(q, d)
        zero([directional_q+2*(M*Y)[0]*q])
        numerator = -s.diff(q, c)*Z[0]-s.diff(q, d)*Z[1]
        zero([numerator-2*(M*Y)[0]*q])
    print('Pfaffian factor, horizontal cubic action, and factor-swapped conic-log criterion: PASS')


def main():
    orthogonal_identities()
    full_jacobi_identities()
    print('The four e=0 profiles are covered by the geometric theorem; other profiles are not asserted.')


if __name__ == '__main__':
    main()
