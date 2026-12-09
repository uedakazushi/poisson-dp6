"""Finite exact algebra for exhaustion of pure mixed rank six.

2026-12-10 / v0.61.  The manuscript proves the Grassmann incidence and gcd
branches for arbitrary supports.  This verifies all coordinate families,
all graph parameters in degree-filtered wedge arguments, and the explicit
minimal-nilpotent hyperplane obstruction.  No finite sample is used as an
exhaustion argument.
"""
from itertools import combinations

import sympy as s

import check_product_puremixed_rankthree as r
from check_product_puremixed_support_reduction import coefficient_matrix
from check_product_puremixed_large_support import bracket_span, rank, span

E = r.elementary
a, b = s.symbols('a b')
x = s.Matrix([a, b])
R, T = s.Matrix([1, 0]), s.Matrix([0, 1])


def wedge(u, v):
    return s.expand(s.det(s.Matrix.hstack(u, v)))


def zero(value):
    entries = value if isinstance(value, s.MatrixBase) else [value]
    assert all(s.expand(v) == 0 for v in entries), value


def homogeneous(f, degree):
    return s.expand(sum(c*a**i*b**j for (i, j), c in s.Poly(f, a, b).terms()
                        if i+j == degree))


def coeff(forms, monomials=None):
    return coefficient_matrix(forms, (a, b), monomials)[0].T


def sltwo(prefix):
    h, e, f = s.symbols(prefix+'h '+prefix+'e '+prefix+'f')
    return s.Matrix([[h, e], [f, -h]]), (h, e, f)


def incidence_identity():
    z = s.Matrix(3, 1, s.symbols('z0:3'))
    alpha = s.Matrix(1, 3, s.symbols('a0:3'))
    p = s.Matrix(3, 1, s.symbols('p0:3'))
    m = s.Matrix(3, 3, s.symbols('m0:9'))
    m -= s.trace(m)*s.eye(3)/3
    zero(s.trace(m*(p*alpha-(alpha*p)[0]*s.eye(3)/3))-(alpha*m*p)[0])
    # A rank-one trace-zero dual normal gives the seven-plane X10=0.
    n = E(0, 1)
    d1, d2 = E(1, 1)-s.eye(3)/3, E(2, 2)-s.eye(3)/3
    parabolic = [d1, d2, E(0, 1), E(0, 2), E(1, 2), E(2, 1)]
    assert all(s.trace(n*v) == 0 for v in parabolic)
    assert rank(span(parabolic)) == 6 and rank(bracket_span(parabolic)) == 5
    zero(n*n)
    print('Trace-incidence identity and minimal-nilpotent orthogonal '
          'parabolic with derived rank 5: PASS')


def moving_line_families():
    v1, v2, w1, w2 = s.symbols('v1 v2 w1 w2')
    z0, z1, z2 = s.symbols('z0 z1 z2')
    z = s.Matrix([z0, z1, z2])
    d1, d2 = E(1, 1)-s.eye(3)/3, E(2, 2)-s.eye(3)/3
    p = E(0, 1)+v1*E(1, 0)+v2*E(2, 0)
    q = E(0, 2)+w1*E(1, 0)+w2*E(2, 0)
    outside = [d1, E(1, 2), E(2, 1), d2,
               E(0, 1)-v1*E(1, 0)-w1*E(2, 0),
               E(0, 2)-v2*E(1, 0)-w2*E(2, 0)]
    assert s.factor(span(outside)[[0, 4, 5, 7, 1, 2], :].det()) != 0
    for v in outside:
        zero(s.trace(p*v)); zero(s.trace(q*v))
    zero((p*z).cross(q*z).subs(z0, 0))
    fields = [r.field(m, a, b) for m in outside]
    expected = [-a*x-s.Matrix([v1, w1]), -b*x-s.Matrix([v2, w2])]
    for i in range(2): zero(fields[4+i]-expected[i])
    quadratics = [wedge(fields[i], fields[j]) for i, j in [(0, 2), (0, 3), (1, 3)]]
    assert abs(coeff(quadratics).det()) == 1
    cubics = [homogeneous(wedge(fields[i], fields[j]), 3)
              for i, j in [(2, 4), (2, 5), (1, 4), (1, 5)]]
    assert abs(coeff(cubics).det()) == 1
    linear = [wedge(x, fields[4]), wedge(x, fields[5])]
    zero(s.Matrix(linear)-s.Matrix([-w1*a+v1*b, -w2*a+v2*b]))

    j = s.diag(-s.Rational(1, 2), s.Rational(1, 2), 0)
    k = s.diag(s.Rational(1, 3), s.Rational(1, 3), -s.Rational(2, 3))
    p = s.diag(-1, 1, 0)+v1*E(1, 0)+v2*E(2, 0)
    q = E(1, 2)+w1*E(1, 0)+w2*E(2, 0)
    inside = [k, E(1, 0), E(2, 0), E(1, 2),
              E(0, 1)-v1*j-w1*E(2, 1),
              E(0, 2)-v2*j-w2*E(2, 1)]
    assert span(inside)[[8, 3, 6, 5, 1, 2], :].det() != 0
    for v in inside:
        zero(s.trace(p*v)); zero(s.trace(q*v))
    zero((p*z).cross(q*z).subs(z0, 0))
    fields = [r.field(m, a, b) for m in inside]
    selected = [(1, 2), (0, 1), (2, 4), (1, 4), (1, 5),
                (0, 4), (0, 5), (3, 5)]
    forms = [wedge(fields[i], fields[j]) for i, j in selected]
    monomials = [(0, 0), (0, 1), (2, 0), (1, 1), (0, 2),
                 (2, 1), (1, 2), (0, 3)]
    minor = s.factor(coeff(forms, monomials).det())
    assert abs(minor) == 1
    print('Both moving-line pencils with all four parameters: exact trace '
          'duals and degeneracy line; outside quadratic/cubic ranks 3/4 '
          f'plus nonzero linear term; inside constant eight-minor={minor}: PASS')


def common_cokernel_degree_arguments():
    aa, (h, e, f) = sltwo('A')
    b1, _ = sltwo('B1'); b2, _ = sltwo('B2')
    lifts = [b1*x-a*x, b2*x-b*x]
    lower = [wedge(R, T), wedge(x, T), wedge(x, R)]
    assert abs(coeff(lower).det()) == 1
    quadratics = [homogeneous(wedge(v, w), 2) for v, w in
                  [(T, lifts[0]), (R, lifts[0]), (R, lifts[1])]]
    assert abs(coeff(quadratics).det()) == 1
    f_a = wedge(x, aa*x)
    zero(f_a-(f*a*a-2*h*a*b-e*b*b))
    cubics = [homogeneous(wedge(aa*x, w), 3) for w in lifts]
    zero(s.Matrix(cubics)-s.Matrix([a*f_a, b*f_a]))
    cm = coeff(cubics, [(3, 0), (2, 1), (1, 2), (0, 3)])
    zero(cm[[0, 1], :].det()-f*f)
    zero(cm[[2, 3], :].det()-e*e)
    zero(cm[[1, 2], :].det()-(4*h*h+e*f))
    # Their common zero forces h=e=f=0 over C, contrary to A != 0.

    u1, _ = sltwo('U1'); u2, _ = sltwo('U2'); b0, _ = sltwo('B0')
    lift = b0*x-a*x
    for u in (u1, u2):
        zero(homogeneous(wedge(u*x, lift), 3)-a*wedge(x, u*x))
    zero(wedge(x, lift)-wedge(x, b0*x))
    zero(homogeneous(wedge(R, lift), 2)+a*b)
    zero(homogeneous(wedge(T, lift), 2)-a*a)
    for u in (u1, u2, b0):
        assert s.Poly(wedge(x, u*x), a, b).coeff_monomial(b*b) == -u[0, 1]
    # With ell=a, all three b^2 coefficients zero means preservation of ker ell.
    print('Common-cokernel cases: all graph coefficients retained; m=2 '
          'gives ranks 3+3+2; m=1 quadratic obstruction is precisely the '
          'three upper-right block entries: PASS')


def parabolic_endpoints():
    d1, d2 = E(1, 1)-s.eye(3)/3, E(2, 2)-s.eye(3)/3
    cases = [('affine', [d1, d2, E(1, 2), E(2, 1), E(1, 0), E(2, 0)], 6),
             ('point at infinity', [d1, d2, E(2, 1), E(1, 0), E(2, 0), E(0, 1)], 7),
             ('point at origin', [d1, d2, E(1, 2), E(2, 1), E(0, 1), E(0, 2)], 7)]
    for name, matrices, expected_k in cases:
        assert rank(span(matrices)) == 6 and rank(bracket_span(matrices)) == 5
        fields = [r.field(v, a, b) for v in matrices]
        assert rank(coeff([wedge(u, v) for u, v in combinations(fields, 2)])) == expected_k
        print(f'Endpoint {name}: dimension 6, q=5, k={expected_k}: PASS')


def main():
    incidence_identity()
    moving_line_families()
    common_cokernel_degree_arguments()
    parabolic_endpoints()
    print('Pure mixed rank-six geometric finite algebra: PASS. The arbitrary '
          'support exhaustion and the hyperplane obstruction are proved in text.')


if __name__ == '__main__':
    main()
