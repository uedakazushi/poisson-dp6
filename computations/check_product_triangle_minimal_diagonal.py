"""All closed points of the diagonal minimal-Q triangle slice.

2026-12-08 / v0.42. Python 3 + SymPy; all identities are over QQ.
The 18 equations are checked against the full four Jacobi coefficients.
Their zero-cubic part has exactly 17 maximal linear covering families.
Nonzero cubic strata, simultaneous nonzero coefficients, and all resonances
are retained. Membership uses known components, not a tangent-rank guess.
Non-diagonal H at t=0,1 and nonsemisimple gradings are outside the complete
membership theorem.
One non-diagonal t=0 centralizer stratum is reduced exactly at the end;
its last resonant orbit is deliberately not assigned to a component.
"""
from itertools import product

import sympy as s

import check_product_triangle_minimal_affine as old
import check_product_casimir_components as casimir

ob, tb, af = old.ob, old.tb, old.af
a, b, c, d = old.a, old.b, old.c, old.d
E, Q = old.E, old.Q
t, h, k, p, q, r, x, y, f, g, j = s.symbols('t h k p q r x y f g j')
VARIABLES = (t, h, k, p, q, r, x, y, f, g, j)
COEFFICIENTS = (p, q, r, x, y)


def normal(tv=t, hv=h, kv=k, pv=p, qv=q, rv=r,
           xv=x, yv=y, fv=f, gv=g, jv=j):
    tv, hv, kv, pv, qv, rv, xv, yv, fv, gv, jv = map(
        s.sympify, (tv, hv, kv, pv, qv, rv, xv, yv, fv, gv, jv))
    A0 = -tb.minimal.diagonal(tv)
    H = s.diag(hv, kv, -hv-kv)
    P = pv*Q+qv*E(0, 2)+rv*E(2, 1)
    R = (xv*Q+yv*E(0, 2)+qv*(1-2*hv-kv)*E(1, 2)
         -rv*(1+hv+2*kv)*E(2, 0))
    B = -(hv+2*kv)*c*d+fv*d**3+gv*c*d*d+jv*c**3
    return af.affine(A0, H, P, Q, R, B)


def equations():
    return [
        p*(h-k-1), x*(h-k-1), y*(2*h+k-1),
        q*(h+2*k-1)*(2*h+k-1), r*(h+2*k+1)*(2*h+k+1),
        j*(t-2), g*t, f*(2*t-1), k*j, g*(2*h+k), f*(h+k),
        p*(2*h+k+t-2)-2*g*r, q*(3*h+3*k+t-2)-3*f*r,
        3*q*j*(2*h+k-1)+x*(2*h+4*k+t-1),
        y*(2*h+4*k+t-1), g*r*(h+2*k+1),
        q*g*(2*h+k-1),
        q*(h-k+t)*(2*h+k-1)+3*f*r*(h+2*k+1),
    ]


# The entries are: allowed coefficients, equations on (t,h,k).
# Every allowed coefficient may also be zero.
BRANCHES = [
    ((), ()),
    ((y,), (h-(t+3)/6, k+t/3)),
    ((x,), (h-(5-t)/6, k+(t+1)/6)),
    ((r,), (h+2*k+1,)),
    ((r, y), (t-3, h-1, k+1)),
    ((r, x), (t-3, h-s.Rational(1, 3), k+s.Rational(2, 3))),
    ((r,), (2*h+k+1,)),
    ((r, x), (t-5, h, k+1)),
    ((q,), (h-(1+t)/3, k-(1-2*t)/3)),
    ((q, r), (t-2, h-1, k+1)),
    ((q,), (h-(1-2*t)/3, k-(1+t)/3)),
    ((q, x), (t+1, h-1, k)),
    ((q, r), (t-2, h+1, k-1)),
    ((p,), (h-1+t/3, k+t/3)),
    ((p, r), (t-2, h-s.Rational(1, 3), k+s.Rational(2, 3))),
    ((p, r), (t-3, h, k+1)),
    ((p, q, x, y), (t-1, h-s.Rational(2, 3), k+s.Rational(1, 3))),
]


def branch(index):
    active, grade = BRANCHES[index]
    rule = dict(s.solve(grade, (t, h, k))) if grade else {}
    rule.update({v: 0 for v in COEFFICIENTS if v not in active})
    rule.update({f: 0, g: 0, j: 0})
    return normal().subs(rule, simultaneous=True)


def coefficient_ideal_and_cubics():
    actual = [co for value in ob.base.jacobi(normal())
              for co in s.Poly(s.expand(value), a, b, c, d).coeffs()]
    tb.same_ideal(actual, equations(), VARIABLES)
    inverse = s.Symbol('inverse')
    for name, nonzero, expected in [
        ('f', f, [g, j, 2*t-1, h+k, p, x, y,
                  q+2*f*r, r*(h-1)*(h+1)]),
        ('g', g, [f, j, t, 2*h+k, q, x, y,
                  p+g*r, r*(1-3*h)]),
        ('j', j, [f, g, t-2, k, p, q, x, y,
                  r*(h+1)*(2*h+1)]),
    ]:
        tb.same_ideal(equations()+[inverse*nonzero-1],
                      expected+[inverse*nonzero-1],
                      (inverse, *VARIABLES))
        print(name, 'nonzero: full localized coefficient ideal PASS', flush=True)
    # The alternative f,g,j nonzero cases are disjoint: their t values differ.
    # The displayed irreducible families include their zero-parameter limits.
    cubics = [
        normal(s.Rational(1, 2), h, -h, 0, 0, 0, 0, 0, f, 0, 0),
        normal(0, h, -2*h, 0, 0, 0, 0, 0, 0, g, 0),
        normal(0, s.Rational(1, 3), -s.Rational(2, 3),
               -g*r, 0, r, 0, 0, 0, g, 0),
        normal(2, h, 0, 0, 0, 0, 0, 0, 0, 0, j),
    ]
    cubics += [normal(s.Rational(1, 2), hh, -hh,
                      0, -2*f*r, r, 0, 0, f, 0, 0)
               for hh in (1, -1)]
    cubics += [normal(2, hh, 0, 0, 0, r, 0, 0, 0, 0, j)
               for hh in (-s.Integer(1), -s.Rational(1, 2))]
    for pi in cubics:
        tb.zero(ob.base.jacobi(pi))
        tb.minimal.global84(pi)
    conic_f = s.Matrix([[0, h/2, 0], [h/2, 0, 0], [0, 0, f]])
    conic_j = s.Matrix([[0, 0, -h/2], [0, j, 0], [-h/2, 0, 0]])
    assert s.factor(conic_f.det()) == -f*h*h/4
    assert s.factor(conic_j.det()) == -j*h*h/4
    print('Full Jacobi/18 equations; cubic closed-point strata and smooth-conic certificates PASS',
          flush=True)


def complete_linear_cover():
    # Nonzero p,q,r,x,y impose these linear alternatives, respectively.
    gates = {
        p: [(h-1+t/3, k+t/3)],
        q: [(h-(1+t)/3, k-(1-2*t)/3),
            (h-(1-2*t)/3, k-(1+t)/3)],
        r: [(h+2*k+1,), (2*h+k+1,)],
        x: [(h-(5-t)/6, k+(t+1)/6)],
        y: [(h-(t+3)/6, k+t/3)],
    }

    def canonical(active, grade):
        return tuple(active), tuple(s.groebner(grade, t, h, k, domain=s.QQ))

    possible = set()
    for choices in product(*(range(len(options)+1) for options in gates.values())):
        active = [v for v, choice in zip(gates, choices) if choice]
        grade = [eq for v, choice in zip(gates, choices) if choice
                 for eq in gates[v][choice-1]]
        value = canonical(active, grade)
        if value[1] != (s.Integer(1),):
            possible.add(value)
    bases = {grade: s.groebner(grade, t, h, k, domain=s.QQ)
             for _, grade in possible}

    def contained(small, big):
        return (set(small[0]) <= set(big[0])
                and all(bases[small[1]].reduce(eq)[1] == 0 for eq in big[1]))

    maximal = {small for small in possible
               if not any(small != big and contained(small, big) for big in possible)}
    expected = {canonical(active, grade) for active, grade in BRANCHES}
    assert maximal == expected and len(maximal) == 17
    # These are covering families of actual closed points, not merely
    # necessary conditions obtained by removing zero-coefficient branches.
    for index in range(17):
        pi = branch(index)
        tb.zero(ob.base.jacobi(pi))
        tb.minimal.global84(pi)
    print('All 72 support/grading choices: exactly 17 maximal linear covering families PASS',
          flush=True)


def torus_and_direct_memberships():
    lam, mu, nu = s.symbols('lambda mu nu', nonzero=True)
    pi = normal(fv=0, gv=0, jv=0)
    moved = tb.push(pi, [lam*a, mu*b, mu*c, nu*d],
                    [a/lam, b/mu, c/mu, d/nu])
    rule = {p: lam*p/mu, q: lam*q/nu, r: lam*nu*r/mu,
            x: lam*x/mu**2, y: lam*y/(mu*nu)}
    tb.zero(moved-pi.subs(rule, simultaneous=True))
    # R=0 families: the previous full constant-two-boundary theorem applies.
    R = x*Q+y*E(0, 2)+q*(1-2*h-k)*E(1, 2)-r*(1+h+2*k)*E(2, 0)
    for index in (0, 3, 8, 9, 13, 14):
        active, grade = BRANCHES[index]
        substitution = dict(s.solve(grade, (t, h, k))) if grade else {}
        substitution.update({v: 0 for v in COEFFICIENTS if v not in active})
        tb.zero(R.subs(substitution, simultaneous=True))
    # For the x-only and y-only families, the target c=0,d=0 boundaries
    # are logarithmic, and B is a nonzero triangle when t != 1.
    for index in (1, 2):
        pi = branch(index)
        assert all(s.cancel(pi[i, 2]).subs(c, 0) == 0 for i in (0, 1))
        assert all(s.cancel(pi[i, 3]).subs(d, 0) == 0 for i in (0, 1))
    direct = normal(hv=(t+3)/6, kv=-t/3, pv=0, qv=0, rv=0,
                    xv=0, fv=0, gv=0, jv=0)
    tb.zero([direct[2, 3]-(t-1)*c*d/2])
    direct = normal(hv=(5-t)/6, kv=-(t+1)/6, pv=0, qv=0, rv=0,
                    yv=0, fv=0, gv=0, jv=0)
    tb.zero([direct[2, 3]-(t-1)*c*d/2])
    # The two previously certified new components occur without restriction
    # on their displayed coefficient parameters.
    direct = normal(hv=-(k+1)/2, pv=0, qv=0, xv=0, yv=0, fv=0, gv=0, jv=0)
    tb.zero(direct-old.family(t, (1+3*k)/2, r))
    tb.zero(branch(4)-old.resonant(r, y))
    print('Universal torus action; constant boundaries; two logarithmic target boundaries; B/D identities PASS',
          flush=True)


def matrix(obj):
    answer = s.zeros(4)
    for ij, polynomial in obj.items():
        value = sum(co*s.prod(v**n for v, n in zip((a, b, c, d), mon))
                    for mon, co in polynomial.items())
        answer[ij], answer[ij[::-1]] = s.expand(value), -s.expand(value)
    return answer


def casimir_and_orbit_memberships():
    # q != 0 is normalized to q=1 by lambda=1/q, mu=nu=1.
    # t != 0 is sufficient for the following map; closedness covers t=0.
    pi = normal(hv=(1-2*t)/3, kv=(1+t)/3,
                pv=0, qv=1, rv=0, xv=0, yv=0, fv=0, gv=0, jv=0)
    moved = -tb.push(pi, [b, a, c/t, d/t], [b, a, t*c, t*d])
    expected = matrix(ob.engine.sum_objects(zip(
        [-t/2, t/2, 1-t/2], casimir.standard_same_family())))
    tb.zero(moved-expected)
    # (r,x) at t=5: Q_y^triangle.
    pi = branch(7).subs({r: 1, x: 1})
    moved = tb.push(pi, [-b/a, 1/a, -2*d/c, 2/c],
                    [1/b, -a/b, 2/d, -c/d])
    chi_half = af.normal(s.Rational(1, 2), -s.Rational(1, 2),
                         s.Integer(1), -s.Rational(1, 2), s.Integer(0))
    tb.zero(moved-2*tb.push(chi_half, [c, d, a, b], [c, d, a, b]))
    # (p,r) at t=3: P_y^triangle.
    pi = branch(15).subs({p: 1, r: 1})
    moved = tb.push(pi, [1/b, a/b, 2/c, 4*d/c],
                    [b/a, 1/a, 2/c, d/(2*c)])
    eta = ob.minimal_family().subs(ob.x, s.Rational(1, 2))
    eta[1, 3] += a+2*c
    eta[3, 1] -= a+2*c
    tb.zero(moved+2*tb.push(eta, [c, d, a, b], [c, d, a, b]))
    print('All six coefficients: q branch in K_s, rx(t=5) in Q_y, pr(t=3) in P_y PASS',
          flush=True)


def conic_pencils():
    epsilon = s.Symbol('epsilon')
    for index, rule, values in [
        (5, {r: 1, x: 1}, [0, 0, -a*b*c, 0, -b*b*c, c**3]),
        (11, {q: 1, x: 1}, [1, 1, c, 0, 2, 0]),
        (12, {q: 1, r: 1}, [1, 2, 0, d, 0, 0]),
        (16, {}, [1, 0, 0, 0, 0, 0]),
    ]:
        pi = branch(index).subs(rule)
        pencil = pi+epsilon*old.six(values)
        tb.zero(ob.base.jacobi(pencil))
        tb.minimal.global84(pencil)
        if index == 5:
            tb.zero([pencil[2, 3]-c*d-epsilon*c**3])
        else:
            tb.zero([pencil[0, 1]-a*b-epsilon])
    half = s.Rational(1, 2)
    first_conic = s.Matrix([[epsilon, 0, 0], [0, 0, half], [0, half, 0]])
    second_conic = s.Matrix([[0, 0, half], [0, epsilon, 0], [half, 0, 0]])
    assert first_conic.det() == second_conic.det() == -epsilon/4
    print('Four actual global Poisson pencils; smooth conic+secant for epsilon != 0 PASS',
          flush=True)


def resonant_zero_centralizer():
    """Exact next input; not a claim of full non-diagonal membership."""
    u, v, z, kappa, inverse = s.symbols('u v z kappa inverse')
    A0 = -tb.minimal.diagonal(s.Integer(0))
    H = s.diag(h, k, -h-k)+u*E(0, 2)+v*E(2, 0)
    B = c*(v/2-(h+2*k)*d+g*d*d)
    full_B = tb.minimal.Bfull
    first = ob.coefficients([
        ob.lie(A0, full_B), ob.lie(Q, full_B)-ob.wedge(H, Q)])
    tb.same_ideal(first+[g-tb.minimal.q[7]],
                  ob.coefficients([full_B-B]),
                  (*tb.minimal.q, h, k, u, v, g))
    tb.same_ideal(ob.coefficients([ob.lie(H, B)])+[inverse*v-1],
                  [k, u+2*g, inverse*v-1],
                  (inverse, h, k, u, v, g))
    # On v != 0, k=0 and g=-u/2. This target matrix preserves A0 and Q.
    T = s.Matrix([[1, 0, -h/v], [0, 1, 0], [0, 0, 1/v]])
    source_H = s.diag(h, 0, -h)+u*E(0, 2)+v*E(2, 0)
    tb.zero(T*A0*T.inv()-A0)
    tb.zero(T*Q*T.inv()-Q)
    tb.zero(T*source_H*T.inv()-((h*h+u*v)*E(0, 2)+E(2, 0)))
    source = af.affine(A0, source_H, s.zeros(3), Q, s.zeros(3),
                       c*(v/2-h*d-u*d*d/2))
    normalized = af.affine(A0, kappa*E(0, 2)+E(2, 0),
                           s.zeros(3), Q, s.zeros(3), c*(1-kappa*d*d)/2)
    tb.zero(tb.target_push(source, T)-normalized.subs(kappa, h*h+u*v))

    # Keep the four-dimensional full centralizer P of Q and every R entry.
    rv = s.symbols('rv0:8')
    P = z*s.diag(1, 1, -2)+p*Q+q*E(0, 2)+r*E(2, 1)
    R = s.Matrix([[rv[0], rv[2], rv[3]], [rv[4], rv[1], rv[5]],
                  [rv[6], rv[7], -rv[0]-rv[1]]])
    H = kappa*E(0, 2)+E(2, 0)
    B = c*(1-kappa*d*d)/2
    actual = list(tb.comm(H, P)+tb.comm(Q, R)-P)+list(tb.comm(H, R)-R)
    actual += ob.coefficients([
        ob.lie(A0, B), ob.lie(H, B),
        ob.lie(P, B)-ob.wedge(A0, P)+ob.wedge(Q, R),
        ob.lie(Q, B)-ob.wedge(H, Q),
        ob.lie(R, B)-ob.wedge(A0-H, R)])
    reduced_P = r*((2*kappa+1)*Q/3+E(2, 1))
    reduced_R = r*(kappa-1)*(2*s.diag(1, 0, -1)-E(0, 2)+4*E(2, 0))/6
    expected = list(P-reduced_P)+list(R-reduced_R)+[r*(kappa-1)*(4*kappa-1)]
    tb.same_ideal(actual, expected, (*rv, z, p, q, r, kappa))
    for rule in ({r: 0}, {kappa: 1}, {kappa: s.Rational(1, 4)}):
        pi = af.affine(A0, H, reduced_P, Q, reduced_R, B).subs(rule)
        tb.zero(ob.base.jacobi(pi))
        tb.minimal.global84(pi)
    print('Additional t=0, H20!=0: full coefficient reduction r(kappa-1)(4kappa-1)=0 PASS',
          flush=True)
    print('The kappa=1/4, r!=0 component membership is not claimed by this additional reduction.',
          flush=True)


def main():
    coefficient_ideal_and_cubics()
    complete_linear_cover()
    torus_and_direct_memberships()
    casimir_and_orbit_memberships()
    conic_pencils()
    resonant_zero_centralizer()
    print('PASS: every closed point of the full diagonal minimal-Q slice belongs to known components.',
          flush=True)


if __name__ == '__main__':
    main()
