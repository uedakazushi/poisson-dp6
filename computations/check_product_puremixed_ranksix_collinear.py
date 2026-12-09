"""Rank-six pure mixed supports containing a maximal collinear three-plane.

2026-12-10 / v0.61.  Checks the actual projective unipotent normalization,
universal exterior minors of both two-parameter normal forms, the source
hyperplane bracket bounds, and an exact Poisson example whose collinear
support is non-Lie.  The support Jacobi inequalities and the geometric
classification of deficient bracket images are cited in the manuscript;
this checker does not substitute a finite sample for those arguments.
"""
from itertools import combinations

import sympy as s

import check_product_puremixed_parabolic as parabolic
import check_product_puremixed_rankthree as ranks
from check_product_puremixed_five_exclusions import (
    D1, D2, H, K, P, Q, R, T, U, V, brackets, columns)
from check_product_puremixed_ss import zero
from check_product_puremixed_support_reduction import coefficient_matrix, exact_rank

a, b, c, d = ranks.COORDS
HP = (H, P, Q)


def quotient(matrix):
    """The unique representative modulo h_p with zero top row."""
    return (matrix-s.Rational(3, 2)*matrix[0, 0]*H
            -matrix[0, 1]*P-matrix[0, 2]*Q).applyfunc(s.expand)


def wedge(left, right):
    return s.expand(s.det(s.Matrix.hstack(ranks.field(left, a, b),
                                         ranks.field(right, a, b))))


def exterior_rank(support):
    expressions = [wedge(left, right) for left, right in combinations(support, 2)]
    return exact_rank(coefficient_matrix(expressions, (a, b))[0])


def source_brackets():
    x0, x1, x2, y0, y1, y2 = s.symbols('x0:3 y0:3')
    bx, by = x0*K+x1*U+x2*V, y0*K+y1*U+y2*V
    # Any two stabilizing directions give a five-plane whose bracket image
    # is contained in <P,Q,[bx,by]>, without a Poisson hypothesis on it.
    proposed = columns((P, Q, ranks.bracket(bx, by)))
    actual = columns(brackets((*HP, bx, by)))
    assert proposed.rank() == 3
    assert actual.rank() == proposed.row_join(actual).rank() == 3
    # These identities also cover specializations where bx,by are dependent.
    zero(ranks.bracket(H, bx))
    zero(ranks.bracket(H, by))
    for z in (bx, by):
        for w in (P, Q):
            zero(quotient(ranks.bracket(w, z)))
            assert ranks.bracket(w, z)[0, 0] == 0
    # Two independent moving directions force the whole bracket image.
    x, y = R+bx, T+by
    eight = [ranks.bracket(H, P), ranks.bracket(H, Q),
             ranks.bracket(H, x), ranks.bracket(H, y),
             ranks.bracket(P, x), ranks.bracket(Q, y),
             ranks.bracket(P, y), ranks.bracket(Q, x)]
    assert s.expand(columns(eight).det()) == -1
    print('All source parameters: stabilizing five-plane bracket bound 3, '
          'two moving directions bracket minor -1 PASS', flush=True)


def actual_unipotent_normalization():
    u1, u2, v1, v2, z0, z1, z2 = s.symbols('u1 u2 v1 v2 z0:3')
    g, gi = s.eye(3)+u1*P+u2*Q, s.eye(3)-u1*P-u2*Q
    zero(g*gi-s.eye(3))
    for value in HP:
        zero(quotient(g*value*gi))
    matrix = v1*R+v2*T+z0*K+z1*U+z2*V
    lower = matrix[1:, 1:]
    vu = s.Matrix([v1, v2])*s.Matrix([[u1, u2]])
    expected = matrix.copy()
    expected[1:, 1:] = lower-vu+s.trace(vu)*s.eye(2)/2
    zero(quotient(g*matrix*gi)-expected)

    alpha, beta, gamma, delta = s.symbols('alpha beta gamma delta')
    sx, sy = R+alpha*U+beta*V, T+gamma*U+delta*V
    gs, gis = g.subs({u1: delta, u2: alpha}), gi.subs({u1: delta, u2: alpha})
    zero(quotient(gs*K*gis)-K)
    zero(quotient(gs*sx*gis)-(R+beta*V-delta*K/2))
    zero(quotient(gs*sy*gis)-(T+gamma*U+alpha*K/2))

    nx, ny = R+alpha*K+beta*V, T+gamma*K+delta*V
    gn = g.subs({u1: 2*alpha, u2: -2*gamma})
    gni = gi.subs({u1: 2*alpha, u2: -2*gamma})
    zero(quotient(gn*U*gni)-U)
    zero(quotient(gn*nx*gni)-(R+beta*V+2*gamma*U))
    zero(quotient(gn*ny*gni)-(T+(delta-2*alpha)*V))
    print('Actual projective unipotents: quotient formula and both '
          'two-parameter normalizations hold identically PASS', flush=True)


def universal_exterior_minors():
    beta, gamma, delta = s.symbols('beta gamma delta')
    xs, ys = R+beta*V, T+gamma*U
    xn, yn = R+beta*V, T+delta*V
    cases = [
        ('semisimple', (*HP, K, xs, ys),
         ((H, K), (P, K), (Q, K), (P, ys), (Q, xs), (H, ys), (H, xs), (xs, ys)),
         (2*a*b, 2*a*a*b, 2*a*b*b, gamma*a*b*b-a*a,
          b*b-beta*a*a*b, gamma*b*b-a, b-beta*a*a, 1-beta*gamma*a*b),
         (a*b, a*a*b, a*b*b, a*a, b*b, a, b, s.Integer(1)), 8),
        ('nilpotent', (*HP, U, xn, yn),
         ((H, U), (P, U), (Q, U), (H, xn), (P, xn), (H, yn), (P, yn), (xn, yn)),
         (b*b, a*b*b, b**3, b-beta*a*a, a*b-beta*a**3,
          -a-delta*a*a, -a*a-delta*a**3, 1+delta*a),
         (b*b, a*b*b, b**3, b, a*b, a, a*a, s.Integer(1)), 1),
    ]
    for name, support, pairs, expected, monomials, determinant in cases:
        assert columns(support).rank() == 6
        expressions = [wedge(left, right) for left, right in pairs]
        zero([found-wanted for found, wanted in zip(expressions, expected)])
        minor = s.Matrix([[s.Poly(expr, a, b).coeff_monomial(mon)
                           for expr in expressions] for mon in monomials])
        assert s.expand(minor.det()) == determinant
        print(f'{name}: universal exterior 8-by-8 minor {determinant}, '
              'hence exterior rank at least 8 for every parameter PASS', flush=True)


def non_lie_collinear_example():
    # This is the existing line-parabolic semisimple family at (0,1,1,0).
    source = (D1, D2, U, V, R, T)
    target = (2*D1, -2*D2, -P, -Q, -Q/2+2*R-2*V, -P+U+4*T)
    normal = (*HP, K, R-V, T+U/4)
    assert columns(source).rank() == columns(target).rank() == 6
    assert columns(target).row_join(columns(normal)).rank() == 6
    assert columns(brackets(source)).rank() == 5
    assert columns(brackets(target)).rank() == 8
    assert exterior_rank(source) == 6 and exterior_rank(target) == 10
    bivector = ranks.pure_tensor(source, target, s.eye(6))
    ranks.check_jacobi(bivector)
    frame, pp, qq = parabolic.family('line', 'ss')
    known = parabolic.tensor('line', frame, pp, qq).subs(
        dict(zip(parabolic.z, (0, 1, 1, 0))))
    zero(bivector-known)
    print('Exact rank-six Poisson example: parabolic support q/k=5/6, '
          'h_p-containing non-Lie support q/k=8/10 PASS', flush=True)


def main():
    source_brackets()
    actual_unipotent_normalization()
    universal_exterior_minors()
    non_lie_collinear_example()
    print('PASS: maximal-collinear rank-six reduction and its non-Lie '
          'example. Exhaustiveness and component membership use the manuscript.')


if __name__ == '__main__':
    main()
