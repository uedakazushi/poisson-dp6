"""The regular-nilpotent double-line chart and its two reduced branches.

2026-12-07 / v0.37. Python 3 + SymPy.
All 64 mixed and ten second-pure coefficients are retained before the stated
constant conjugacies. The m7 != 0 chart is normalized to m7=-1.
The quotient ideal is computed by reversible rational row operations and
constant-coefficient polynomial eliminations, followed by a three-variable
Groebner comparison. This is a fixed-pure normalized chart, not a claim about
the full local ring in 84 variables. No scratch files are needed.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product as engine
import check_product_order_two_pencil_tangent as base

a, b, c, d = base.coords
r, h = s.symbols('r h')


def pi_matrix(U, V, B):
    pi = base.bivector(U, V, B)
    pi[0, 1], pi[1, 0] = a, -a
    return pi


def dictionary(pi):
    return {ij: {mon: value for mon, value in s.Poly(s.expand(pi[ij]), *base.coords).terms()
                 if value}
            for ij in engine.PAIRS if pi[ij] != 0}


def row_reduce(U, V, B, equations):
    """An isomorphism of quotient algebras; all pivots are in QQ."""
    free = sorted((U.free_symbols | V.free_symbols | B.free_symbols)-set(base.coords), key=str)
    while equations and free:
        equations = sorted(set(s.expand(q) for q in equations)-{s.S.Zero}, key=s.default_sort_key)
        polys = [s.Poly(q, *free) for q in equations]
        monomials = sorted(set().union(*(set(q.monoms()) for q in polys)),
                           key=lambda m: (-sum(m), tuple(-j for j in m)))
        matrix = s.Matrix([[q.coeff_monomial(m) for m in monomials] for q in polys])
        reduced, pivots = DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rref()
        reduced = reduced.to_Matrix()
        terms = [s.prod(v**j for v, j in zip(free, m)) for m in monomials]
        equations = [s.expand(sum(reduced[i, j]*q for j, q in enumerate(terms)))
                     for i in range(len(pivots))]
        linear = [equations[i] for i, j in enumerate(pivots) if sum(monomials[j]) <= 1]
        if not linear:
            break
        answer = s.linsolve(linear, free)
        assert answer != s.EmptySet
        rule = dict(zip(free, next(iter(answer))))
        U = U.subs(rule, simultaneous=True).applyfunc(s.expand)
        V = V.subs(rule, simultaneous=True).applyfunc(s.expand)
        B = s.expand(B.subs(rule, simultaneous=True))
        equations = [s.expand(q.subs(rule, simultaneous=True)) for q in equations]
        free = sorted((U.free_symbols | V.free_symbols | B.free_symbols)-set(base.coords), key=str)
    return U, V, B, free, equations


def polynomial_eliminate(U, V, B, free, equations):
    """Remove v whenever q = nonzero rational * v + polynomial(other variables)."""
    while True:
        candidates = []
        for i, q in enumerate(equations):
            for v in free:
                coefficient = s.diff(q, v)
                if coefficient != 0 and not coefficient.free_symbols:
                    candidates.append((s.count_ops(q), -int(str(v)[1:]), i, v, coefficient))
        if not candidates:
            break
        _, _, i, v, coefficient = min(candidates, key=lambda z: z[:3])
        value = s.expand(v-equations[i]/coefficient)
        assert v not in value.free_symbols
        rule = {v: value}
        U = U.subs(rule).applyfunc(s.expand)
        V = V.subs(rule).applyfunc(s.expand)
        B = s.expand(B.subs(rule))
        equations = sorted(set(s.expand(q.subs(rule)) for q in equations)-{s.S.Zero},
                           key=s.default_sort_key)
        free.remove(v)
    return U, V, B, free, equations


def regular_chart():
    rule = dict.fromkeys(base.xs[16:32], 0)
    rule.update({base.xs[18]: 1, base.xs[21]: 1, base.xs[24]: 1, base.xs[25]: 2})
    U = base.U.subs(rule, simultaneous=True)
    V = base.V.subs(rule, simultaneous=True)
    B = base.B
    N = base.E(1, 0)+base.E(2, 1)
    H = s.diag(-1, 0, 1)
    assert U.subs({a: 0, b: 0}) == N
    assert V.subs({a: 0, b: 0}) == H
    assert H*N-N*H == N
    equations = base.coeffs(base.jacobi(pi_matrix(U, V, B)), base.coords)
    U, V, B, free, equations = row_reduce(U, V, B, equations)
    assert len(free) == 32 and len(equations) == 95
    # At closed points of m7=0, U|a=0 is triangular and nilpotent.
    # Its diagonal gives m4=m6=m47. The following Jacobi consequence
    # then gives m47^2=0, hence all three are zero on the reduced locus.
    product = base.xs[47]*(base.xs[4]-2*base.xs[47])
    assert any(s.cancel(q/product).is_Rational for q in equations)
    closed_rule = {base.xs[j]: 0 for j in [4, 6, 7, 47]}
    CU, CV, CB, cf, ce = row_reduce(
        U.subs(closed_rule), V.subs(closed_rule), B.subs(closed_rule),
        [s.expand(q.subs(closed_rule)) for q in equations])
    assert len(cf) == 18 and len(ce) == 38
    assert all(CU[i, j] == CV[i, j] == 0 for i, j in [(0, 1), (0, 2), (1, 2)])
    print('Closed m7=0 reduced locus: simultaneous triangular target support; remaining 18 variables/38 equations: PASS', flush=True)
    # The nonzero coefficient is normalized by a permitted constant action.
    rule = {base.xs[7]: -1}
    U, V, B = U.subs(rule), V.subs(rule), B.subs(rule)
    equations = [s.expand(q.subs(rule)) for q in equations]
    U, V, B, free, equations = row_reduce(U, V, B, equations)
    assert len(free) == 20 and len(equations) == 70
    U, V, B, free, equations = polynomial_eliminate(U, V, B, free, equations)
    u, v, w = base.xs[0], base.xs[37], base.xs[6]
    assert free == [u, v, w] and len(equations) == 35
    x, y = u+3*v, 4*u-12*v+9*w*w
    actual = s.groebner(equations, *free, domain=s.QQ, order='grevlex')
    expected = s.groebner([x*x*y, x*y*y], *free, domain=s.QQ, order='grevlex')
    assert list(actual) == list(expected)
    print('Full 64+10 coefficient system: 32/95 -> 20/70 -> QQ[u,v,w]/(x^2 y,x y^2): PASS', flush=True)
    return U, V, B, (u, v, w)


def normal_family(sign, parameter=r):
    R = parameter
    if sign == -1:
        U = s.Matrix([
            [a*R*(2*b*R+1), -4*a*a*R*R+b, -a*(2*b*R-1)],
            [b*R+1, -2*a*R, -b],
            [a*R*R*(2*b*R+1), -4*a*a*R**3+b*R+1, -a*R*(2*b*R-1)]])
        V = s.Matrix([
            [2*b*b*R*R-1, -4*a*b*R*R, -2*b*(b*R-1)],
            [0, 0, 0],
            [2*b*R*R*(b*R+1), -4*a*R*R*(b*R+1), -2*b*b*R*R+1]])
        B = -c*(2*R*c*c+(d-R)**2)
    else:
        U = s.Matrix([
            [a*R*(2*b*R-1), b, -a*(2*b*R-1)],
            [4*a*a*R**3+b*R+1, 2*a*R, -4*a*a*R*R-b],
            [a*R*R*(2*b*R+1), b*R+1, -a*R*(2*b*R+1)]])
        V = s.Matrix([
            [2*b*b*R*R-1, 0, -2*b*(b*R-1)],
            [4*a*R*R*(b*R+1), 0, -4*a*b*R*R],
            [2*b*R*R*(b*R+1), 0, -2*b*b*R*R+1]])
        B = -c*(d-R)**2
    return U, V, B


def normalization_checks(U, V, B, variables):
    u, v, w = variables
    N = base.E(1, 0)+base.E(2, 1)
    T = s.eye(3)+h*N+h*h*N*N/2
    moved_U = (T*U.subs(b, b-h*a)*T.inv()).applyfunc(s.expand)
    moved_V = (T*(V+h*U).subs(b, b-h*a)*T.inv()).applyfunc(s.expand)
    moved_B = s.expand(B.subs({c: c-h, d: d-h*c+h*h/2}, simultaneous=True))
    changed = {u: u-s.Rational(9, 2)*h*(h+w),
               v: v+s.Rational(3, 2)*h*(h+w), w: w+2*h}
    for sign in [-1, 1]:
        relation = {u: -3*v if sign == -1 else 3*v-s.Rational(9, 4)*w*w}
        base.zero([(q).subs(relation) for q in moved_U-U.subs(changed, simultaneous=True)])
        base.zero([(q).subs(relation) for q in moved_V-V.subs(changed, simultaneous=True)])
        base.zero([(moved_B-B.subs(changed, simultaneous=True)).subs(relation)])
        expected_U, expected_V, expected_B = normal_family(sign)
        at_zero = {u: sign*3*r, v: r, w: 0}
        base.zero(U.subs(at_zero, simultaneous=True)-expected_U)
        base.zero(V.subs(at_zero, simultaneous=True)-expected_V)
        base.zero([B.subs(at_zero, simultaneous=True)-expected_B])
        pi = pi_matrix(expected_U, expected_V, expected_B)
        base.zero(base.jacobi(pi))
        engine.coordinates(dictionary(pi))
    lam, mu = s.symbols('lam mu', nonzero=True)
    T0 = s.diag(1, mu/lam, mu*mu/(lam*lam))
    S0 = base.matrices[0]
    transformed = T0*S0*T0.inv()/mu
    assert s.cancel(-transformed[0, 2]-base.xs[7]*lam*lam/mu**3) == 0
    print('Constant conjugacy, source shear/scales, two full normal families, universal Jacobi: PASS', flush=True)


def rank_certificate(pi, expected, minor=None):
    point = dictionary(pi)
    engine.coordinates(point)
    assert not engine.jacobi(point)
    J = s.Matrix(engine.derivative_matrix(point))
    denominator = s.ilcm(*[q.q for q in J])
    J = J*denominator
    result = engine.rank_certificate([[int(q) for q in row] for row in J.tolist()])
    assert result[0] == expected
    assert DomainMatrix.from_Matrix(J).convert_to(s.QQ).rank() == expected
    if minor is not None:
        assert result[3] == minor
    return result[3]


def zero_point_membership():
    U, V, B = normal_family(1, 0)
    pi = pi_matrix(U, V, B)
    delta = s.zeros(4)
    values = [b*b, c*(a*c+2*b), a*c*d+b*d-2,
              -b*c*c, -c*(b*d-2), -c*c*d]
    for ij, value in zip(engine.PAIRS, values):
        delta[ij], delta[ij[::-1]] = value, -value
    t = s.symbols('t')
    base.zero(base.jacobi(pi+t*delta))
    target = pi+delta
    assert target[0, 1] == a+b*b
    pf = s.expand(target[0, 1]*target[2, 3]-target[0, 2]*target[1, 3]+target[0, 3]*target[1, 2])
    assert s.expand(pf.subs({a: 1, b: 0})-(-2*c**3+c*c-4*c-2*d)) == 0
    assert s.Matrix(8, 8, engine.coordinates(dictionary(target))[10:74]).rank() == 5
    minor = rank_certificate(target, 65)
    print(f'Common r=0 point: integral cubic residual pencil into J; Jacobi rank65/minor{minor}: PASS', flush=True)


def minus_membership():
    U, V, B = normal_family(-1, 1)
    pi = pi_matrix(U, V, B)
    values = [a*b-a*b*b-2*a**3,
              (4*a*a*d-4*a*a+4*a*b*c-2*a*c-b*d+b+1)/4,
              a*(2*b*d-2*b-d),
              a*b*d-a*b-a+b*b*c-b*c,
              2*(b-1)*(b*d-b-1), -c*(d-2)]
    delta = s.zeros(4)
    for ij, value in zip(engine.PAIRS, values):
        delta[ij], delta[ij[::-1]] = value, -value
    t = s.symbols('t')
    pencil = pi+t*delta
    base.zero(base.jacobi(pencil))
    assert s.expand(pencil[0, 1]-a*(1+t*b-t*b*b-2*t*a*a)) == 0
    assert s.expand(pencil[2, 3]+c*(2*c*c+d*d+(t-2)*d+1-2*t)) == 0
    y0, y1, y2 = s.symbols('y0 y1 y2')
    source_q = y0*y0+t*y0*y2-t*y2*y2-2*t*y1*y1
    target_q = 2*y1*y1+y2*y2+(t-2)*y0*y2+(1-2*t)*y0*y0
    assert s.expand(s.det(s.hessian(source_q, (y0, y1, y2))/2)-t*t*(t+4)/2) == 0
    assert s.expand(s.det(s.hessian(target_q, (y0, y1, y2))/2)+t*(t+4)/2) == 0
    sample = 4*pencil.subs(t, 1)
    rank_certificate(sample, 67, 54)
    mixed = s.Matrix(8, 8, engine.coordinates(dictionary(sample))[10:74])
    assert int(mixed.det()) % 101 == 73
    rank_certificate(pi, 67, 41)
    D = s.Matrix(engine.parameter_matrix(dictionary(pi), []))
    derivative = dictionary(pi_matrix(*normal_family(-1)).diff(r).subs(r, 1))
    family_D = s.Matrix(engine.parameter_matrix(dictionary(pi), [derivative, dictionary(pi)]))
    assert D.rank() == 15 and family_D.rank() == 16
    print('Minus family: exact conic-pair pencil, mixed8, Jacobi rank67/minor54, actual family dimension16: PASS', flush=True)



def plus_research_direction():
    """Exact compatible direction used to prove the entire plus branch lies in J."""
    entries = {
        1: -s.Rational(1, 2), 2: 1, 7: -2, 12: -1, 14: -1, 15: -2,
        16: 2, 20: -2, 22: -2, 23: -1, 24: 1, 26: s.Rational(1, 2),
        27: 1, 36: 1, 39: 1, 42: -s.Rational(1, 2), 43: -1,
        45: s.Rational(3, 2), 49: -s.Rational(1, 2), 50: 2, 51: -2,
        53: 2, 58: 2, 59: 4, 61: -2, 65: -2, 68: -2, 70: 2,
        74: 1, 76: -1, 81: -1, 82: 1}
    return engine.sum_objects((coefficient, engine.BASIS[i])
                              for i, coefficient in entries.items())


def plus_membership():
    """A certified J point on the pencil, then all nonzero r by one G orbit."""
    point = dictionary(pi_matrix(*normal_family(1, 1)))
    delta = plus_research_direction()
    delta_coordinates = engine.coordinates(delta)
    delta_rule = dict(zip(base.xs, delta_coordinates[10:74]))
    displayed_U = s.Matrix([
        [-2*a*a+b/2-s.Rational(1, 2), -2*a, 2*a*a+b/2],
        [-2*a*b-a, 0, 2*a*b-a],
        [-2*a*a+3*b/2, -2*a, 2*a*a-b/2+s.Rational(1, 2)]])
    displayed_V = s.Matrix([
        [-2*a*b, -b, 2*a*b],
        [-2*b*b-2*b+1, 2*a, 2*b*b-2*b],
        [-2*a*b+2*a, 1-b, 2*a*b-2*a]])
    base.zero(base.U.subs(delta_rule)-displayed_U)
    base.zero(base.V.subs(delta_rule)-displayed_V)
    assert not engine.jacobi(delta) and not engine.jacobi_derivative(point, delta)
    t = s.symbols('t')
    family = engine.sum_objects([(1, point), (t, delta)])
    def expression(poly):
        return s.expand(sum(co*s.prod(z**k for z, k in zip(base.coords, mon))
                            for mon, co in poly.items()))
    six = [expression(family.get(ij, {})) for ij in engine.PAIRS]
    assert s.expand(six[0]-a-t*(b*b-b/2-2*a*a)) == 0
    assert s.expand(six[5]-(d-1)*(t*c*c-c*(d-1)-t*(d+1))) == 0
    sample = s.zeros(4)
    for ij, coefficient in zip(engine.PAIRS, six):
        sample[ij], sample[ij[::-1]] = 2*coefficient.subs(t, 1), -2*coefficient.subs(t, 1)
    rank_certificate(sample, 65, 81)
    assert s.Matrix(8, 8, engine.coordinates(dictionary(sample))[10:74]).rank() == 8
    L = 4*a*c+8*a-4*b*c+b*d-5*b-1
    Q = (c-2*a*(d-1))**2-2*(b*(d-1)-1)*(b*(d-1)-d)
    pf = s.expand(six[0]*six[5]-six[1]*six[4]+six[2]*six[3])
    assert s.expand(pf.subs(t, 1)+L*Q/2) == 0
    # Constant changes of the two projective planes identify t=1 with the
    # certified family of product_trivial_conic_linear_line, parameter s0.
    target = s.zeros(4)
    for ij, coefficient in zip(engine.PAIRS, six):
        target[ij], target[ij[::-1]] = coefficient.subs(t, 1), -coefficient.subs(t, 1)
    coordinates = engine.coordinates(dictionary(target))
    U = base.U.subs(dict(zip(base.xs, coordinates[10:74])))
    V = base.V.subs(dict(zip(base.xs, coordinates[10:74])))
    rt = s.sqrt(2)
    aa, bb = s.symbols('aa bb')
    source_a = 4*(b-s.Rational(1, 4)+rt*(a-s.Rational(1, 4)))
    source_b = -4*(b-s.Rational(1, 4)-rt*(a-s.Rational(1, 4)))
    inverse = {a: s.Rational(1, 4)+rt*(aa+bb)/16,
               b: s.Rational(1, 4)+(aa-bb)/8}
    T = s.Matrix([
        [-s.Rational(1, 4), 0, s.Rational(1, 4)],
        [-s.Rational(5, 8)+rt/2, -s.Rational(1, 2)+rt/4, s.Rational(1, 8)],
        [s.Rational(5, 8)+rt/2, s.Rational(1, 2)+rt/4, -s.Rational(1, 8)]])
    assert s.simplify(T.det()-rt/16) == 0
    source_D = s.Matrix([source_a, source_b]).jacobian([a, b])
    assert s.simplify(source_D.det()+32*rt) == 0
    scale = 1/(2*rt)
    pure_a = (scale*source_D.det()*target[0, 1]).subs(inverse, simultaneous=True)
    assert s.simplify(pure_a-aa*bb+1) == 0
    Up = (scale*T*(source_D[0, 0]*U+source_D[0, 1]*V)*T.inv()).subs(
        inverse, simultaneous=True).applyfunc(s.simplify)
    Vp = (scale*T*(source_D[1, 0]*U+source_D[1, 1]*V)*T.inv()).subs(
        inverse, simultaneous=True).applyfunc(s.simplify)
    s0 = (rt-1)/2
    h0 = s.Rational(1, 4)
    assert s.simplify(s0*(s0+1)-h0) == 0
    expected_U = s.Matrix([
        [-aa*(s0+1), 0, 1],
        [aa*bb*h0+s0+2, aa, -bb*s0],
        [-aa*aa*h0, 0, aa*s0]])
    expected_V = s.Matrix([
        [-bb*s0, -1, 0],
        [bb*bb*h0, bb*(s0+1), 0],
        [-aa*bb*h0+s0-1, -aa*(s0+1), -bb]])
    assert all(s.simplify(q) == 0 for q in Up-expected_U)
    assert all(s.simplify(q) == 0 for q in Vp-expected_V)
    Y = s.Matrix([1, c, d])
    forward_y, inverse_y = T*Y, T.inv()*Y
    pure_b = s.cancel(scale*T.det()*target[2, 3]/forward_y[0]**3).subs(
        {c: inverse_y[1]/inverse_y[0], d: inverse_y[2]/inverse_y[0]},
        simultaneous=True)
    assert s.simplify(pure_b+c*d+h0) == 0

    # Every nonzero r is equivalent to r=1; retain the full symbolic identity.
    lam = s.symbols('lam', nonzero=True)
    diagonal = s.diag(lam**3, lam**2, 1/lam, 1/lam**2)
    inverse = {a: a/lam**3, b: b/lam**2, c: c*lam, d: d*lam**2}
    moved = (diagonal*pi_matrix(*normal_family(1))*diagonal.T/lam**2).applyfunc(
        lambda q: s.cancel(q.subs(inverse, simultaneous=True)))
    base.zero(moved-pi_matrix(*normal_family(1, r/lam**2)))
    print('Plus branch: compatible pencil, exact constant identification with J, Jacobi65/minor81, all-r scaling: PASS', flush=True)


def research_inputs():
    """Secondary calculations retained for restarting; no full local-ring claim."""
    pi = pi_matrix(*normal_family(1, 0))
    point = dictionary(pi)
    values = [
        [2*b*b, 3*a*c*c+5*b*c, 3*a*c*d+b*d-3, 0, 3*c, 0],
        [2*a*b, 3*a*c+b, b*c, 0, 2, 0],
        [-a*b*b, 4*a*a*d+a*b*c, 2*a*b*d-a,
         4*a*b*d-4*a+b*b*c, 2*b*b*d-2*b, c],
        [-b**3, 3*a*a*c*d+3*a*b*d+4*a, 3*a*a*d*d-a*c+b,
         3*a*b*c*d-3*a*c+3*b*b*d-b, 3*a*b*d*d-2*b*c, c*c+2*d],
        [0, 3*a*c, 0, 0, 0, c**3]]
    directions = []
    for row in values:
        matrix = s.zeros(4)
        for ij, coefficient in zip(engine.PAIRS, row):
            matrix[ij], matrix[ij[::-1]] = coefficient, -coefficient
        directions.append(dictionary(matrix))
    J = s.Matrix(engine.derivative_matrix(point))
    D = s.Matrix(engine.parameter_matrix(point, []))
    E = s.Matrix.hstack(*(s.Matrix(engine.coordinates(z)) for z in directions))
    assert J*E == s.zeros(160, 5)
    assert J.rank() == 64 and D.rank() == 15 and D.row_join(E).rank() == 20
    left = s.Matrix.hstack(*J.T.nullspace()).T
    xx = s.symbols('x0:5')
    obstruction = s.zeros(160, 1)
    for i in range(5):
        for j in range(i, 5):
            value = (engine.jacobi(directions[i]) if i == j else
                     engine.jacobi_derivative(directions[i], directions[j]))
            obstruction += xx[i]*xx[j]*s.Matrix(engine.coordinates(value, engine.TARGET, engine.TKEYS))
    equations = [s.expand(q) for q in left*obstruction if q != 0]
    actual = s.groebner(equations, *xx, domain=s.QQ)
    expected = s.groebner([xx[4]*xx[i] for i in [0, 2, 3]], *xx, domain=s.QQ)
    assert list(actual) == list(expected)
    print('Common point: five transverse directions and second obstruction x4*(x0,x2,x3): PASS', flush=True)



def main(include_research=False):
    U, V, B, variables = regular_chart()
    normalization_checks(U, V, B, variables)
    zero_point_membership()
    minus_membership()
    plus_membership()
    if include_research:
        research_inputs()
    print('PASS: open regular double-line chart and certified membership assertions.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--research-inputs', action='store_true')
    main(parser.parse_args().research_inputs)
