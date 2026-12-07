"""Resonant and nonsemisimple gradings in the minimal-Q affine triangle slice.

2026-12-08 / v0.44. Python 3 + SymPy, exact QQ coefficient ideals.
Retains the full 4-dimensional P centralizer, all eight R entries and all
ten B coefficients. Closed-point coverings are distinguished from the
possibly nonreduced coefficient ideals. Three actual global Poisson
deformations give membership in the previously solved diagonal slice.
The t=0, H20!=0 reduction is supplied by the earlier diagonal checker;
its final resonant orbit is identified here with P_x^triangle. Together
with the existing diagonal theorem, every minimal-Q grading is covered.
"""
import sympy as s

import check_product_triangle_minimal_affine as old

ob, tb, af = old.ob, old.tb, old.af
a, b, c, d = old.a, old.b, old.c, old.d
E, Q = old.E, old.Q
S = E(2, 1)
h, k, u, v, g, kappa = s.symbols('h k u v g kappa')
z, p, q, r, x, y = s.symbols('z p q r x y')
rv = s.symbols('rv0:8')
Pfull = z*s.diag(1, 1, -2)+p*Q+q*E(0, 2)+r*S
Rfull = s.Matrix([[rv[0], rv[2], rv[3]],
                  [rv[4], rv[1], rv[5]],
                  [rv[6], rv[7], -rv[0]-rv[1]]])
Bfull = tb.minimal.Bfull
Bvars = tb.minimal.q
Pvars = (z, p, q, r)


def grading(t):
    return -tb.minimal.diagonal(s.sympify(t))


def equations(A, H, P, R, B):
    matrix = (list(tb.comm(A, H))+list(tb.comm(Q, A)-Q)
              +list(tb.comm(Q, P))
              +list(tb.comm(H, P)+tb.comm(Q, R)-P)
              +list(tb.comm(H, R)-R))
    cubic = ob.coefficients([
        ob.lie(A, B), ob.lie(H, B),
        ob.lie(P, B)-ob.wedge(A, P)+ob.wedge(Q, R),
        ob.lie(Q, B)-ob.wedge(H, Q),
        ob.lie(R, B)-ob.wedge(A-H, R),
    ])
    return [s.expand(value) for value in matrix+cubic if value != 0]


def jacobi_coefficients(pi):
    return [value for residual in ob.base.jacobi(pi)
            for value in s.Poly(s.expand(residual), a, b, c, d).coeffs()
            if value != 0]


def full_comparison(A, H, expected, variables):
    actual = equations(A, H, Pfull, Rfull, Bfull)
    tb.same_ideal(actual, expected, variables)
    tb.same_ideal(actual, jacobi_coefficients(
        af.affine(A, H, Pfull, Q, Rfull, Bfull)), variables)


def linear_spaces_and_conjugacies():
    general = Rfull
    for A, H in [
        (grading(0), s.diag(h, k, -h-k)+u*E(0, 2)+v*E(2, 0)),
        (grading(1), s.diag(h, k, -h-k)+u*E(1, 2)+v*S),
        (grading(0)-E(0, 2), h*s.diag(1, -2, 1)+u*E(0, 2)),
        (grading(1)-S, h*s.diag(-2, 1, 1)+u*S),
    ]:
        dimension = 4 if A in (grading(0), grading(1)) else 2
        linear = s.linear_eq_to_matrix(list(tb.comm(A, general)), rv)[0]
        assert len(linear.nullspace()) == dimension
        tb.zero(tb.comm(A, H))
        linear = s.Matrix(list(H)).jacobian((h, k, u, v))
        assert linear.rank() == dimension
    central = s.linear_eq_to_matrix(list(tb.comm(Q, general)), rv)[0]
    assert len(central.nullspace()) == 4
    tb.zero(tb.comm(Q, Pfull))

    # Every transformation preserves both the grading A and Q.
    cases = [
        (grading(0), s.diag(h, k, -h-k)+u*E(0, 2),
         s.eye(3)+u/(2*h+k)*E(0, 2), s.diag(h, k, -h-k)),
        (grading(0), h*s.diag(1, -2, 1)+u*E(0, 2),
         s.diag(1, 1, u), h*s.diag(1, -2, 1)+E(0, 2)),
        (grading(1), s.diag(h, k, -h-k)+v*S,
         s.eye(3)-v/(h+2*k)*S, s.diag(h, k, -h-k)),
        (grading(1), s.diag(h, -h/2, -h/2)+v*S,
         s.diag(1, 1, 1/v), s.diag(h, -h/2, -h/2)+S),
    ]
    for A, H, T, expected in cases:
        tb.zero(T*A*T.inv()-A)
        tb.zero(T*Q*T.inv()-Q)
        tb.zero(T*H*T.inv()-expected)
    A = grading(1)
    H = s.diag(h, k, -h-k)+u*E(1, 2)+v*S
    B = v*c*c-(h+2*k)*c*d-u*d*d
    T = s.Matrix([[1, 0, 0], [0, 1, 0], [0, k+h/2, u]])
    kap = u*v+(h+2*k)**2/4
    Hnormal = s.diag(h, -h/2, -h/2)+E(1, 2)+kap*S
    tb.zero(T*A*T.inv()-A)
    tb.zero(T*Q*T.inv()-Q)
    tb.zero(T*H*T.inv()-Hnormal)
    tb.zero(tb.target_push(af.affine(A, H, s.zeros(3), Q, s.zeros(3), B), T)
            -af.affine(A, Hnormal, s.zeros(3), Q, s.zeros(3), kap*c*c-d*d))
    print('Full centralizers and all A,Q-preserving conjugacies PASS', flush=True)


def semisimple_resonant_reductions():
    A = grading(0)
    H = h*s.diag(1, -2, 1)+E(0, 2)
    first = ob.coefficients([ob.lie(A, Bfull),
                            ob.lie(Q, Bfull)-ob.wedge(H, Q)])
    B = c*(3*h*d+g*d*d)
    tb.same_ideal(first+[g-Bvars[7]], ob.coefficients([Bfull-B]),
                  (*Bvars, h, g))
    tb.zero([ob.lie(H, B)-3*h*c*d*d])
    expected = list(Pfull)+list(Rfull)+[h]+[
        Bvars[i] for i in range(10) if i != 7]
    full_comparison(A, H, expected, (*rv, *Pvars, *Bvars, h))

    A = grading(1)
    Hgeneral = s.diag(h, k, -h-k)+u*E(1, 2)+v*S
    Bgeneral = v*c*c-(h+2*k)*c*d-u*d*d
    first = ob.coefficients([ob.lie(A, Bfull),
                            ob.lie(Q, Bfull)-ob.wedge(Hgeneral, Q)])
    tb.same_ideal(first, ob.coefficients([Bfull-Bgeneral]),
                  (*Bvars, h, k, u, v))
    H = s.diag(h, -h/2, -h/2)+E(1, 2)+kappa*S
    expected = list(Pfull)+list(Rfull)+ob.coefficients([Bfull-kappa*c*c+d*d])
    full_comparison(A, H, expected, (*rv, *Pvars, *Bvars, h, kappa))
    H = s.diag(h, -h/2, -h/2)+S
    expected = list(Pfull-r*S)+list(Rfull+r*E(2, 0))
    expected += ob.coefficients([Bfull-c*c])+[r*(3*h+2)]
    full_comparison(A, H, expected, (*rv, *Pvars, *Bvars, h))
    print('t=0 upper resonance and full t=1: full P/R/B ideals and full Jacobi PASS',
          flush=True)


def jordan_reductions():
    A = grading(0)-E(0, 2)
    H = h*s.diag(1, -2, 1)+u*E(0, 2)
    expected = list(Pfull)+list(Rfull)+[h]+[
        Bvars[i] for i in range(10) if i != 7]
    full_comparison(A, H, expected, (*rv, *Pvars, *Bvars, h, u))

    A = grading(1)-S
    H = h*s.diag(-2, 1, 1)+u*S
    alpha = 3*h+1
    nine = [alpha*p+u*q, alpha*q, (u+1)*p, (u+1)*q,
            alpha*x+u*y, alpha*y, (2*u+1)*x, (2*u+1)*y,
            (3*h-1)*r]
    expected = [z]+list(Rfull-x*Q-y*E(0, 2)+r*E(2, 0))
    expected += ob.coefficients([Bfull-u*c*c])+nine
    actual = equations(A, H, Pfull, Rfull, Bfull)+[x-rv[2], y-rv[3]]
    variables = (*rv, *Bvars, z, p, q, r, x, y, h, u)
    tb.same_ideal(actual, expected, variables)
    tb.same_ideal(actual,
                  jacobi_coefficients(af.affine(A, H, Pfull, Q, Rfull, Bfull))
                  +[x-rv[2], y-rv[3]], variables)
    # Polynomial consequences certify q^2=y^2=0; no assertion that the
    # original coefficient ideal is radical is made.
    ideal = s.groebner(nine, p, q, r, x, y, h, u, domain=s.QQ)
    assert ideal.reduce(q*q)[1] == ideal.reduce(y*y)[1] == 0
    # On closed points q=y=0. Then each nonzero p,r,x fixes h and/or u;
    # simultaneous nonzero coefficients are impossible by these equations.
    closed = [p*(3*h+1), p*(u+1), r*(3*h-1),
              x*(3*h+1), x*(2*u+1)]
    tb.same_ideal(nine+[q, y], closed+[q, y], (p, q, r, x, y, h, u))
    for rule in ({p: 0, r: 0, x: 0},
                 {h: -s.Rational(1, 3), u: -1, r: 0, x: 0},
                 {h: s.Rational(1, 3), p: 0, x: 0},
                 {h: -s.Rational(1, 3), u: -s.Rational(1, 2), p: 0, r: 0}):
        tb.zero(s.Matrix(nine).subs({q: 0, y: 0}).subs(rule))
    for product in (p*r, p*x, r*x):
        assert ideal.reduce(product)[1] == 0
    print('Both nonsemisimple gradings: exact full ideals; nine equations and four closed families PASS',
          flush=True)


def actual_deformations():
    epsilon = s.Symbol('epsilon')
    A = grading(1)
    H = s.diag(-s.Rational(2, 3)+epsilon,
               s.Rational(1, 3)-2*epsilon, s.Rational(1, 3)+epsilon)+S
    P, R, B = r*S, (3*epsilon-1)*r*E(2, 0), c*c+3*epsilon*c*d
    pi = af.affine(A, H, P, Q, R, B)
    T = s.eye(3)+S/(3*epsilon)
    expected = af.affine(A, s.diag(-s.Rational(2, 3)+epsilon,
                        s.Rational(1, 3)-2*epsilon, s.Rational(1, 3)+epsilon),
                         P, Q, R, 3*epsilon*c*d)
    cases = [('semisimple lower resonance', pi, T, expected)]

    for name, hh, uu, P, R in [
        ('Jordan r family', (1+2*epsilon*u)/3, u, r*S,
         -r*(1+epsilon*u)*E(2, 0)),
        ('Jordan x family', -s.Rational(1, 3)-epsilon/6,
         -s.Rational(1, 2), s.zeros(3), x*Q),
    ]:
        A = grading(1+epsilon)-S
        Hdiag = s.diag(-2*hh+epsilon*uu, hh, hh-epsilon*uu)
        H = Hdiag+uu*S
        pi = af.affine(A, H, P, Q, R, uu*(c*c-epsilon*c*d))
        T = s.eye(3)-S/epsilon
        expected = af.affine(grading(1+epsilon), Hdiag, P, Q, R,
                             -epsilon*uu*c*d)
        cases.append((name, pi, T, expected))
    for name, pi, T, expected in cases:
        tb.zero(ob.base.jacobi(pi))
        tb.minimal.global84(pi)
        tb.zero(tb.target_push(pi, T)-expected)
        tb.zero(ob.base.jacobi(expected))
        print(name, 'universal global Poisson deformation and exact diagonalization PASS',
              flush=True)


def last_orbit():
    A = grading(0)
    H = E(0, 2)/4+E(2, 0)
    P = r*(Q/2+S)
    R = -r*(2*s.diag(1, 0, -1)-E(0, 2)+4*E(2, 0))/8
    pi = af.affine(A, H, P, Q, R, c*(1-d*d/4)/2)
    forward = [b, 2*a/r, 2*c/(d-2), -(d+2)/(d-2)]
    inverse = [r*b/2, a, -2*c/(d+1), 2*(d-1)/(d+1)]
    source = s.Matrix([[1, 0, 0], [0, 0, 1], [0, 2/r, 0]])
    target = s.Matrix([[-2, 0, 1], [0, 2, 0], [-2, 0, -1]])
    assert source.det() == -2/r and target.det() == 8
    expected = ob.minimal_family().subs(ob.x, s.Rational(1, 2))
    expected += old.six([0, 0, 0, 0, a+2*c, 0])
    tb.zero(-tb.push(pi, forward, inverse)-expected)
    tb.zero(ob.base.jacobi(pi))
    tb.minimal.global84(pi)
    print('t=0 final kappa=1/4 orbit: universal r!=0 six-coefficient identity to P_x triangle PASS',
          flush=True)


def main():
    linear_spaces_and_conjugacies()
    semisimple_resonant_reductions()
    jordan_reductions()
    actual_deformations()
    last_orbit()
    print('PASS: all residual minimal-Q gradings, including the last t=0 orbit, belong to known components.',
          flush=True)


if __name__ == '__main__':
    main()
