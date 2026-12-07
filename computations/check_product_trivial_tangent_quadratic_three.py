"""Exclude every quadratic metric with a linear row and determinant valuation 3.

2026-12-07 / v0.34.  The common module retains all 64 global mixed
coefficients and all ten pure coefficients.  Exact QQ ideal operations
show that the rank-three row gives a square quadratic form and that the
contact pencil gives a singular quadratic form.  No parameter is assumed
generic and no branch is discarded by division by a parameter.
"""
import sympy as s
import check_product_order_two_pencil_tangent as base
import check_product_trivial_tangent_quadratic_metric as common

a, b, c, d = base.coords
f = base.f
m = base.xs
Y = common.Y
y0, y1, y2 = Y


def jacobi_coefficients(U, V, pure):
    B = pure.subs({y0: 1, y1: c, y2: d})
    return base.coeffs(base.jacobi(base.bivector(U, V, B)), base.coords)


def linear_reduction(equations, variables):
    """Keep the whole rational row space, then eliminate constant pivots.

    Both operations preserve the ideal together with the recorded linear
    equations. Returning this presentation avoids reconstructing a costly
    Groebner basis in the original twenty-two variables.
    """
    original = list(variables)
    free = list(variables)
    maps = dict(zip(original, original))
    equations = list(equations)
    while True:
        polys = [s.Poly(q, *free) for q in equations]
        monomials = sorted(set().union(*(set(q.monoms()) for q in polys)),
                           key=lambda z: (sum(z), z), reverse=True)
        matrix = s.Matrix([[q.coeff_monomial(z) for z in monomials] for q in polys])
        reduced, pivots = matrix.rref()
        monomial_values = [s.prod(v**n for v, n in zip(free, z)) for z in monomials]
        equations = [s.Add(*(reduced[i, j]*monomial_values[j]
                             for j in range(len(monomials)) if reduced[i, j]))
                     for i in range(len(pivots))]
        linear = [q for q in equations if s.Poly(q, *free).total_degree() <= 1]
        if not linear:
            return equations, free, maps
        solution = s.linsolve(linear, free)
        assert solution != s.EmptySet
        values = next(iter(solution))
        rule = dict(zip(free, values))
        remaining = sorted(set().union(*(q.free_symbols for q in values)), key=str)
        assert len(remaining) < len(free)
        equations = [s.expand(q.subs(rule, simultaneous=True)) for q in equations]
        equations = [q for q in equations if q != 0]
        maps = {v: s.expand(q.subs(rule, simultaneous=True)) for v, q in maps.items()}
        free = remaining


def full_rank_row():
    U, V, pure, Q, free = common.linear_factor_system(3, 'rank3')
    assert len(free) == 19
    equations = jacobi_coefficients(U, V, pure)
    actual = common.short_gb(equations, free)
    expected = [m[20]+2*m[47]*m[63], m[29]-s.Rational(1, 2), m[33], m[34],
                m[36]-m[63], m[38], m[39]-s.Rational(1, 2), m[41]+1, m[43],
                m[45]-m[63], m[46]-m[47]*m[63], m[47]*m[63]**2+s.Rational(1, 2),
                m[54]-m[63], m[55]-1, m[57], m[58], m[60], m[62]]
    assert actual == list(base.gb(expected, free))
    # The ideal itself forces m63 != 0.  This parametrization loses no point.
    t = s.symbols('t', nonzero=True)
    values = {20: 1/t, 29: s.Rational(1, 2), 33: 0, 34: 0, 36: t, 38: 0,
              39: s.Rational(1, 2), 41: -1, 43: 0, 45: t, 46: -1/(2*t),
              47: -1/(2*t*t), 54: t, 55: 1, 57: 0, 58: 0, 60: 0, 62: 0, 63: t}
    rule = {m[i]: value for i, value in values.items()}
    common.zero([q.subs(rule, simultaneous=True) for q in actual])
    quadratic = s.expand((Y.T*Q*Y)[0].subs(rule, simultaneous=True))
    line = 2*t*t*y0+(2*a*t*t+t)*y1+(2*a*t+2*b*t*t+1)*y2
    common.zero([quadratic+line*line/(4*t*t)])
    U = U.subs(rule, simultaneous=True)
    V = V.subs(rule, simultaneous=True)
    pure = pure.subs(rule, simultaneous=True)
    common.zero(jacobi_coefficients(U, V, pure))
    print('u=3, rank-three row: exact full Jacobi ideal; every quadratic quotient is a square: PASS')


def contact_row():
    U, V, pure, Q, free = common.linear_factor_system(3, 'contact')
    assert len(free) == 22
    equations = jacobi_coefficients(U, V, pure)
    reduced_equations, remaining, maps = linear_reduction(equations, free)
    assert len(remaining) == 17 and len(reduced_equations) == 29
    G = base.gb(reduced_equations, remaining)
    assert len(G.polys) == 32
    # These five linear consequences have rational constant pivots only.
    rule = {m[20]: 0, m[49]: 0, m[51]: 0, m[55]: 0, m[18]: m[54]}
    assert maps == {v: rule.get(v, v) for v in free}
    U1 = U.subs(rule, simultaneous=True).applyfunc(s.expand)
    V1 = V.subs(rule, simultaneous=True).applyfunc(s.expand)
    B1 = s.expand(pure.subs(rule, simultaneous=True).subs({y0: 1, y1: c, y2: d}))
    displayed_U = s.Matrix([
        [-a*m[54], -a*a*m[54]+a*m[17], 0],
        [m[54], a*m[54]-m[17], 0],
        [a*m[3]+b*m[61]+m[19], a*a*m[53]+a*b*m[61]+a*m[5]+m[21], m[17]]])
    displayed_V = s.Matrix([
        [a*(1-m[41])/2, -a*b*m[54]-a*m[46]+b, -a*m[47]],
        [(m[41]-1)/2, -a+b*m[54]+m[46], m[47]],
        [a*m[43]+b*m[11]+m[27], a*b*m[53]+a*m[45]+b*b*m[61]+b*m[13]+m[29],
         a*(m[41]+1)/2-b*m[54]-m[46]]])
    displayed_B = m[21]*c**3+2*m[17]*c*c*d+(m[19]-m[5])*c*c+(m[53]-m[3])*c
    common.zero(list(U1-displayed_U)+list(V1-displayed_V)+[B1-displayed_B])
    # The rational row operations above prove equality with the original
    # ideal after adjoining the five linear relations. Also reduce every
    # original Jacobi coefficient as a direct consistency certificate.
    original_reduced = jacobi_coefficients(U1, V1, pure.subs(rule, simultaneous=True))
    common.zero([G.reduce(q)[1] for q in original_reduced])

    # At the ordinary source point (a,b)=(0,1), ell=(1,0,0).
    # Three exact ideal memberships give a zero row of adj(Q), hence det Q=0.
    Q0 = Q.subs(rule, simultaneous=True).subs({a: 0, b: 1})
    cofactors = list(Q0.adjugate()[0, :])
    common.zero([G.reduce(s.expand(q))[1] for q in cofactors])
    print('u=3, contact row: 22 -> 17 parameters; exact 32-polynomial Jacobi basis: PASS')
    print('All three entries of adj(Q)(0,1) in its first row lie in the full Jacobi ideal: PASS')


def main():
    # The other two row types are excluded for symbolic r in the common checker.
    common.basepoint_exclusion()
    full_rank_row()
    contact_row()
    print('PASS: (u,e,d)=(3,2,1) has no nondegenerate quadratic residual.')


if __name__ == '__main__':
    main()
