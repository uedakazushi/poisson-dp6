"""Common exact reduction for quadratic Q and a linear tangent factor.

2026-12-07 / v0.34. All 64 global mixed coefficients are retained. The
four-row geometric cover is proved in the manuscript. A horizontal row
makes Pfaffian divisibility linear; the quotient reconstructs Q. Two
basepoint types force u=2, outside the three remaining valuations.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_order_two_pencil_tangent as base

a, b, c, d = base.coords
f = base.f
y0, y1, y2 = s.symbols('y0 y1 y2')
Y = s.Matrix([y0, y1, y2])
ROWS = {'rank3': s.Matrix([[1, a, b]]),
        'contact': s.Matrix([[1, a, 0]]),
        'line': s.Matrix([[1, b, 0]]),
        'conic': s.Matrix([[a, b, 0]])}
PURE = sum(k*y0**(3-i-j)*y1**i*y2**j for k, (i, j) in
           zip(base.bs, [(i, j) for i in range(4) for j in range(4-i)]))


def zero(values):
    assert all(s.cancel(value) == 0 for value in values)


def horizontal_system(r, name):
    ell = ROWS[name]
    equations = base.coeffs(list(ell*base.V-f*ell.diff(a)-r*s.diff(f, a)*ell)
        + list(ell*base.U+f*ell.diff(b)+r*s.diff(f, b)*ell))
    solution = next(iter(s.linsolve(equations, base.xs)))
    rule = dict(zip(base.xs, solution))
    U = base.U.subs(rule, simultaneous=True).applyfunc(s.expand)
    V = base.V.subs(rule, simultaneous=True).applyfunc(s.expand)
    free = sorted(set().union(*(q.free_symbols for q in solution))
                  & set(base.xs), key=str)
    return U, V, free


def homogeneous_pfaffian(U, V, pure=PURE):
    return s.expand(f*pure-s.det(s.Matrix.hstack(Y, U*Y, V*Y)))


def factor_remainder(U, V, pure, ell):
    substitution = {y0: -(ell[1]*y1+ell[2]*y2)/ell[0]}
    out = s.cancel(homogeneous_pfaffian(U, V, pure).subs(substitution)*ell[0]**3/f)
    assert s.denom(out) == 1
    return out


def linear_factor_system(u, name):
    """Return (U,V,B_hom,Q,free), or None for an inconsistent input."""
    assert u in (0, 1, 3)
    r = s.Rational(u, 3)-1
    ell = ROWS[name]
    U, V, free = horizontal_system(r, name)
    assert len(free) == (19 if name == 'rank3' else 25)
    equations = base.coeffs([factor_remainder(U, V, PURE, ell)], (a, b, y1, y2))
    variables = list(base.bs)+free
    assert all(s.Poly(q, *variables).total_degree() <= 1 for q in equations)
    solution = s.linsolve(equations, variables)
    if solution == s.EmptySet:
        return None
    solution = next(iter(solution))
    rule = dict(zip(variables, solution))
    U = U.subs(rule, simultaneous=True).applyfunc(s.expand)
    V = V.subs(rule, simultaneous=True).applyfunc(s.expand)
    pure = s.expand(PURE.subs(rule, simultaneous=True))
    free = sorted(set().union(*(q.free_symbols for q in solution)), key=str)
    assert len(free) == (19 if name == 'rank3' else 22)
    quotient = s.cancel(homogeneous_pfaffian(U, V, pure)/(ell*Y)[0])
    assert s.denom(quotient) == 1
    Q = s.hessian(quotient, Y)/2
    zero([(Y.T*Q*Y)[0]-quotient])
    assert all(s.Poly(value, a, b).total_degree() <= 2 for value in Q)
    return U, V, pure, Q, free


def short_gb(equations, variables):
    """Exact ideal-preserving rational row operations before Groebner.

    Columns of the coefficient matrix put higher-degree monomials first.
    Linear members of its row space are consequences of the original
    ideal. Eliminating them uses only rational constant pivots. Final
    Groebner output includes all eliminated-variable relations.
    """
    original = list(variables)
    free = list(variables)
    maps = dict(zip(original, original))
    equations = sorted(set(s.expand(q) for q in equations)-{s.S.Zero}, key=s.default_sort_key)
    for _ in original:
        if not equations or not free:
            break
        polys = [s.Poly(q, *free) for q in equations]
        mons = sorted(set().union(*(set(q.monoms()) for q in polys)),
                      key=lambda m: (-sum(m), tuple(-i for i in m)))
        matrix = s.Matrix([[q.coeff_monomial(mon) for mon in mons] for q in polys])
        reduced, pivots = DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rref()
        reduced = reduced.to_Matrix()
        monomials = [s.prod(v**n for v, n in zip(free, mon)) for mon in mons]
        equations = [s.expand(sum(reduced[i, k]*monomial for k, monomial in enumerate(monomials)))
                     for i in range(len(pivots))]
        linear = [equations[i] for i, j in enumerate(pivots) if sum(mons[j]) <= 1]
        if not linear:
            break
        solution = s.linsolve(linear, free)
        if solution == s.EmptySet:
            return [s.S.One]
        rule = dict(zip(free, next(iter(solution))))
        maps = {k: s.expand(v.subs(rule, simultaneous=True)) for k, v in maps.items()}
        equations = sorted(set(s.expand(q.subs(rule, simultaneous=True)) for q in equations)-{s.S.Zero},
                           key=s.default_sort_key)
        free = sorted(set().union(*(q.free_symbols for q in maps.values())), key=str)
    remaining = list(base.gb(equations, free)) if equations and free else equations
    relations = [v-maps[v] for v in original if v != maps[v]]
    return list(base.gb(relations+remaining, original))


def differential_invariants():
    q = s.symbols('q0:6')
    l = s.symbols('l0:3')
    x = s.symbols('x0:8')
    r = s.symbols('r')
    Q = s.Matrix([[q[0], q[1], q[2]], [q[1], q[3], q[4]], [q[2], q[4], q[5]]])
    ell = s.Matrix([l])
    X = s.Matrix([[x[0], x[2], x[3]], [x[4], x[1], x[5]], [x[6], x[7], -x[0]-x[1]]])
    Qdot = X.T*Q+Q*X+(r+1)*Q
    ldot = ell*X-r*ell
    positions = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    determinant = Q.det()
    H = (ell*Q.adjugate()*ell.T)[0]
    derivative = lambda P: sum(s.diff(P, v)*Qdot[i, j] for v, (i, j) in zip(q, positions))
    zero([derivative(determinant)-3*(r+1)*determinant,
          derivative(H)+sum(s.diff(H, v)*ldot[i] for i, v in enumerate(l))-2*H])
    print('Universal differential identities: det Q / f^u and (ell adjQ ell^t) / f^2 are constant: PASS')


def basepoint_exclusion():
    r = s.symbols('r')
    for name, monomial, expected in [
            ('line', a*y1*y1*y2, -2*(3*r+1)),
            ('conic', a*b*y1*y1*y2, 3*r+1)]:
        U, V, _ = horizontal_system(r, name)
        remainder = factor_remainder(U, V, PURE, ROWS[name])
        coefficient = s.Poly(remainder, a, b, y1, y2).coeff_monomial(monomial)
        zero([coefficient-expected])
        assert all(expected.subs(r, s.Rational(u, 3)-1) != 0 for u in (0, 1, 3))
    print('Two basepoint types: universal coefficients -2(3r+1), 3r+1 force u=2; all six inputs excluded: PASS')


def main():
    differential_invariants()
    basepoint_exclusion()
    for u in (0, 1, 3):
        for name in ('rank3', 'contact'):
            U, V, pure, Q, free = linear_factor_system(u, name)
            zero([homogeneous_pfaffian(U, V, pure)-(ROWS[name]*Y)[0]*(Y.T*Q*Y)[0]])
            print(f'u={u}, {name}: all 64 mixed coefficients and all pure coefficients; {len(free)} parameters: PASS')
    print('PASS: exhaustive four-row cover has two possible rows, with polynomial quadratic quotient.')


if __name__ == '__main__':
    main()
