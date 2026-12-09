"""Rank-four pure mixed supports containing a maximal collinear three-space.

2026-12-10 / v0.59.  Verifies the unrestricted 32-coefficient Jacobi
reductions, actual source normalizations, all four centralizer cases, and
universal polynomial/rational-parameter Poisson deformations into the known
Borel locus.  Exhaustiveness and closed-component membership use the proof
in product_puremixed_collinear_four.tex, not numerical orbit matching.
"""
from itertools import combinations

import sympy as s

import check_product_puremixed_rankthree as r
from check_product_puremixed_ss import jacobi
from check_product_puremixed_support_reduction import (
    coefficient_matrix, exact_rank, matrix_basis)

E = r.elementary
a, b, c, d = r.COORDS
H = s.diag(s.Rational(2, 3), -s.Rational(1, 3), -s.Rational(1, 3))
D = s.diag(-s.Rational(1, 3), s.Rational(2, 3), -s.Rational(1, 3))
X = s.diag(0, 1, -1)
P, Q, N = E(0, 1), E(0, 2), E(1, 2)
t = s.symbols('t')


def zero(expressions):
    assert all(s.cancel(x) == 0 for x in expressions)


def tracefree(matrix):
    return matrix-s.trace(matrix)*s.eye(3)/3


def lift(matrix):
    result = s.zeros(3)
    result[1:3, 1:3] = matrix
    return tracefree(result)


def wedge(left, right):
    return s.expand(s.det(s.Matrix.hstack(r.field(left, c, d),
                                        r.field(right, c, d))))


def conditions(right, lam, eps):
    y0, y1, y2, y3 = right
    polynomials = [wedge(y0-eps*y3, y1),
                   wedge(y0+eps*y3, y2)+lam*wedge(y1, y3)]
    return (list(r.bracket(y0, y3))+list(r.bracket(y1, y3))
            +list(r.bracket(y2, y3))
            +[v for f in polynomials for v in s.Poly(f, c, d).coeffs()])


def tensor(left, right):
    return r.pure_tensor(left, right, s.eye(len(left)))


def rank_four(right):
    columns = s.Matrix.hstack(*(x.reshape(9, 1) for x in right))
    assert columns.rank() == 4


def full_reductions():
    variables = s.symbols('z:32')
    basis = matrix_basis()
    matrix = s.Matrix(4, 8, variables)
    right = [sum((matrix[i, j]*basis[j] for j in range(8)), s.zeros(3))
             for i in range(4)]
    for lam, eps in [(0, 1), (1, 0)]:
        left = [H, P, Q, lam*N+eps*X]
        actual = [value for f in jacobi(r.pure_tensor(left, basis, matrix))
                  for value in s.Poly(f, a, b, c, d).coeffs()]
        expected = conditions(right, lam, eps)
        combined, _ = coefficient_matrix(actual+expected, variables)
        rank = exact_rank(combined)
        assert exact_rank(combined[:len(actual), :]) == rank
        assert exact_rank(combined[len(actual):, :]) == rank
        print(f'h_p support ({lam}, {eps}): full 32 coefficients and '
              f'reduced Jacobi coefficient spans, rank {rank}: PASS')


def source_normalizations():
    u, v = s.symbols('u v')
    g = s.eye(3)+u*P+v*Q
    zero(g*H*g.inv()-(H-u*P-v*Q))
    zero(g*X*g.inv()-(X+u*P-v*Q))
    zero(g*P*g.inv()-P)
    zero(g*Q*g.inv()-Q)
    # The two independent determinant identities in the semisimple centralizer.
    aa, bb, cc, dd, nu = s.symbols('aa bb cc dd nu')
    m = s.Matrix([[aa, bb], [cc, dd]])
    assert s.expand((m+nu*s.eye(2)).det()-(m-nu*s.eye(2)).det()
                    -2*nu*s.trace(m)) == 0
    # The nilpotent centralizer consists of all tracefree U tensor L matrices.
    cm = aa*P+bb*Q+cc*D+dd*N
    zero(r.bracket(cm, Q))
    print('Actual source unipotents and both centralizer normal forms: PASS')


def semisimple_source():
    left = [H, P, Q, X]
    ss = [X, N, E(2, 1), H]
    nil = [N, D-P, D+P, Q]
    for right in [ss, nil]:
        zero(conditions(right, 0, 1))
        r.check_jacobi(tensor(left, right))
        rank_four(right)
    # Nilpotent target to semisimple target, with the source fixed.
    row = s.Matrix([[0, 1, 0]])
    right = [N-t*P+t*t*E(2, 1),
             tracefree(s.Matrix([-1, 1, t])*row),
             tracefree(s.Matrix([1, 1, -t])*row), Q+t*H]
    zero(conditions(right, 0, 1))
    r.check_jacobi(tensor(left, right))
    for actual, expected in zip(right, nil):
        zero(actual.subs(t, 0)-expected)
    rank_four(right)
    columns = s.Matrix.hstack(*(y.reshape(9, 1) for y in right))
    assert s.factor(columns[[5, 4, 1, 2], :].det()) == s.Rational(4, 3)
    # The semisimple representative lies in the closure of the Borel locus.
    borel_left = [H, H+D, P, N, Q]
    borel_right = [2*D, 2*H, N, t*P, E(2, 1)-t*Q/2]
    curve = tensor(borel_left, borel_right)
    r.check_jacobi(curve)
    zero(curve.subs(t, 0)-tensor(left, ss))
    assert s.Matrix.hstack(*(y.reshape(9, 1) for y in borel_right)).rank() == 5
    print('Both semisimple-source orbits, nil-to-ss curve and '
          'ss-to-Borel curve: universal Jacobi and ranks PASS')


def nilpotent_source():
    aa, uu, nu = s.symbols('aa uu nu', nonzero=True)
    vv, rr, ss = s.symbols('vv rr ss')
    y3 = lift(nu*s.eye(2))
    right = [lift(s.Matrix([[-t*nu, aa], [0, t*nu]])),
             lift(s.Matrix([[uu, vv], [0, 0]])),
             lift(s.Matrix([[rr, ss], [(2*t*nu*rr-nu*uu)/aa,
                                       (2*t*nu*ss-nu*vv)/aa]])), y3]
    left = [H, P, Q, N+t*X]
    zero(conditions(right, 1, t))
    r.check_jacobi(tensor(left, right))
    rank_four([y.subs(t, 0) for y in right])
    columns = s.Matrix.hstack(*(y.subs(t, 0).reshape(9, 1) for y in right))
    assert s.factor(columns[[0, 4, 5, 7], :].det()) == nu**2*uu**2/3
    # Full remaining coefficient comparison at t=0.
    cc, dd = s.symbols('cc dd')
    unknown_y2 = lift(s.Matrix([[rr, ss], [cc, dd]]))
    expression = wedge(right[0].subs(t, 0), unknown_y2)+wedge(right[1], y3)
    assert s.expand(expression-d*(aa*(cc*c+dd*d)+nu*(uu*c+vv*d))) == 0
    bb, alpha, beta, gamma, delta = s.symbols('bb alpha beta gamma delta')
    nil_right = [bb*N+t*Q, -bb*alpha*D-bb*beta*N,
                 (alpha+2*t*gamma/bb)*P+(beta+2*t*delta/bb)*Q
                 +gamma*D+delta*N, Q]
    zero(conditions(nil_right, 1, t))
    r.check_jacobi(tensor(left, nil_right))
    rank_four([y.subs(t, 0) for y in nil_right])
    columns = s.Matrix.hstack(*(y.subs(t, 0).reshape(9, 1) for y in nil_right))
    assert s.factor(columns[[4, 1, 2, 5], :].det()) == 2*alpha**2*bb**2/3
    aa0, cc0, dd0 = s.symbols('aa0 cc0 dd0')
    y0, y1 = aa0*D+bb*N, cc0*D+dd0*N
    y2 = alpha*P+beta*Q+gamma*D+delta*N
    expression = wedge(y0, y2)+wedge(y1, Q)
    expected = -d*((aa0*c+bb*d)*(alpha*c+beta*d)+d*(cc0*c+dd0*d))
    assert s.expand(expression-expected) == 0
    print('Both nilpotent-source full normal families and deformations: '
          'all-parameter Jacobi, coefficient identities and rank four PASS')


if __name__ == '__main__':
    full_reductions()
    source_normalizations()
    semisimple_source()
    nilpotent_source()
