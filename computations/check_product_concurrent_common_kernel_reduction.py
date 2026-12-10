"""Closed-point reduction of the independent common-kernel concurrent chart.

2026-12-10 / v0.66. Python 3 + SymPy.
Three one-parameter branches have nonconstant linear second pure part, so
known double-line membership applies. The fourth is the family proved to
lie in K_vee by check_product_concurrent_kernel_deformation.py.
The only stored input is a rational arithmetic certificate for the empty
m46=0 branch. All its initial polynomials are regenerated here.
"""
import json
from pathlib import Path
import sympy as s
from sympy.polys.domains import QQ
from sympy.polys.rings import ring
import check_product_order_two_pencil_tangent as base
import check_product_doubleline_regular as regular
import check_product_concurrent_common_kernel_input as exceptional

a, b, c, d = base.coords
x = base.xs
engine = regular.engine


def verify_zero_certificate(variables, equations):
    certificate = json.loads(Path(__file__).with_name(
        'product_concurrent_kernel_zero_certificate.json').read_text())
    assert certificate['variables'] == [str(v) for v in variables]
    polynomial_ring, *_ = ring(variables, QQ, order='grevlex')
    inputs = [polynomial_ring.from_expr(q) for q in equations]

    def decode(terms):
        return polynomial_ring.from_dict({tuple(exponent): QQ(coefficient)
                                          for exponent, coefficient in terms})

    values = []
    for index, node in enumerate(certificate['records']):
        if 'input' in node:
            value = inputs[node['input']]
        else:
            assert all(0 <= j < index for j, _ in node['terms'])
            value = sum((decode(multiplier)*values[j] for j, multiplier in node['terms']),
                        polynomial_ring.zero)
        values.append(value)
    assert values[certificate['last']] == polynomial_ring.one
    print(f'm46=0: exact identity 1 in the regenerated residual ideal, '
          f'{len(values)} arithmetic nodes: PASS', flush=True)


def pi_matrix(U, V, B):
    pi = base.bivector(U, V, B)
    pi[0, 1], pi[1, 0] = a*(a-1), -a*(a-1)
    return pi


def reduction():
    rule = {}
    for index, M in [(4, base.E(1, 0)), (7, base.E(2, 0))]:
        rule.update(s.solve(list(base.matrices[index]-M), x[8*index:8*index+8]))
    U, V = base.U.subs(rule), base.V.subs(rule)
    equations = base.coeffs(base.jacobi(pi_matrix(U, V, base.B)), base.coords)
    first = regular.row_reduce(U, V, base.B, equations)
    assert len(equations) == 170 and len(first[3]) == 34 and len(first[4]) == 77
    assert first[0][0, 1] == first[0][0, 2] == 0
    assert s.diff(first[0][0, 0], b) == 0 and s.degree(first[0][0, 0], a) <= 2
    # P,K,P+C+K are nilpotent and preserve <e1,e2>; their induced scalar
    # on the quotient is zero. Thus U00=0 at every closed point.
    zero_rule = dict(zip(x, next(iter(s.linsolve(base.coeffs([U[0, 0]]), x)))))
    U, V = U.subs(zero_rule, simultaneous=True), V.subs(zero_rule, simultaneous=True)
    equations = base.coeffs(base.jacobi(pi_matrix(U, V, base.B)), base.coords)
    for N in [U.subs({a: 0, b: 0}), U.subs({a: 1, b: 0}), U.diff(a, 2)/2]:
        equations.append(s.trace(N*N))
    reduced = regular.row_reduce(U, V, base.B, equations)
    assert len(equations) == 173 and len(reduced[3]) == 31 and len(reduced[4]) == 72
    reduced = regular.polynomial_eliminate(*reduced)
    U, V, B, free, equations = reduced
    assert len(free) == 20 and len(equations) == 61
    for i in [19, 21, 4, 5, 50, 52]:
        assert any(s.cancel(e/(x[46]*x[i])).is_Rational for e in equations)
    print('Full common-kernel coefficients: preserved plane, 31/72 -> 20/61: PASS', flush=True)
    return reduced


def normalize_and_split(data):
    U, V, B, free, equations = data
    ss, tt = s.symbols('ss tt')
    lam = s.symbols('lam', nonzero=True)
    shifted = U.subs(b, b-ss-tt*a).applyfunc(s.expand)
    assert shifted[1, 0].coeff(a, 0).coeff(b, 0) == x[18]-ss
    assert shifted[1, 0].coeff(a, 1) == x[2]-tt
    # b'=lam*b, (c',d')=(lam^2*c,lam^2*d), then total scale1/lam.
    T = s.diag(1, lam**2, lam**2)
    scaled_U = (T*U.subs(b, b/lam)*T.inv()/lam).applyfunc(s.cancel)
    scaled_V = (T*V.subs(b, b/lam)*T.inv()).applyfunc(s.cancel)
    assert scaled_U.diff(b) == base.E(1, 0)+a*base.E(2, 0)
    assert scaled_V[0, 2] == x[46]/lam**2
    # First set m18=m2=0 using the affine source projectivity.
    zero_rule = {x[46]: 0, x[18]: 0, x[2]: 0}
    zero = regular.row_reduce(
        U.subs(zero_rule), V.subs(zero_rule), B.subs(zero_rule),
        [s.expand(e.subs(zero_rule)) for e in equations])
    zero = regular.polynomial_eliminate(*zero)
    assert len(zero[3]) == 16 and len(zero[4]) == 46
    verify_zero_certificate(zero[3], zero[4])
    # If m46 !=0, choose lam^2=m46 over C and normalize m46=1.
    rule = {x[46]: 1, x[18]: 0, x[2]: 0}
    rule.update({x[i]: 0 for i in [19, 21, 4, 5, 50, 52]})
    out = regular.row_reduce(
        U.subs(rule), V.subs(rule), B.subs(rule),
        [s.expand(e.subs(rule)) for e in equations])
    out = regular.polynomial_eliminate(*out)
    U, V, B, free, equations = out
    assert free == [base.bs[0], x[10], x[11], x[8]] and len(equations) == 7
    r, p, q = x[8], x[10], x[11]
    expected = [r*r+1, r*p*p-s.Rational(3, 2)*p-r*q*q+s.Rational(5, 2)*q+r,
                r*p*q-p/2-r*q*q/2-q/4-r/4]
    F, G, H = expected
    assert set(map(s.expand, equations)) == set(map(s.expand,
        [base.bs[0]*F, G, H, p*F, q*F, r*F, F]))
    base.zero([B-base.bs[0]-(q+r)*c+(p+r)*d])
    P, Q = s.symbols('P Q')
    first = s.rem(s.expand(2*expected[1].subs({p: r*P, q: r*Q})), r*r+1, r)
    second = s.rem(s.expand(4*expected[2].subs({p: r*P, q: r*Q})), r*r+1, r)
    base.zero([first+r*(P+Q+2)*(2*P-2*Q-1),
               second+r*(2*Q+1)*(2*P-Q+1)])
    points = [(-s.Rational(3, 2), -2), (-s.Rational(3, 2), -s.Rational(1, 2)),
              (-1, -1), (0, -s.Rational(1, 2))]
    assert set(s.solve([(P+Q+2)*(2*P-2*Q-1), (2*Q+1)*(2*P-Q+1)], [P, Q])) == set(points)
    for sign in [-1, 1]:
        for pv, qv in points:
            at = {r: sign*s.I, p: sign*s.I*pv, q: sign*s.I*qv}
            pi = pi_matrix(U, V, B).subs(at)
            base.zero(base.jacobi(pi))
    # The remaining choice lambda=-1 is lawful and preserves m46=1.
    # It sends (r,p,q,B0) to their negatives, so r=+/-i give the same families.
    sign_rule = {r: -r, p: -p, q: -q, base.bs[0]: -base.bs[0]}
    base.zero(-U.subs(b, -b)-U.subs(sign_rule, simultaneous=True))
    base.zero(V.subs(b, -b)-V.subs(sign_rule, simultaneous=True))
    base.zero([-B-B.subs(sign_rule, simultaneous=True)])
    print('m46=0 ideal is (1); m46!=0 reduces to four isolated (p/r,q/r) values, B0 free: PASS', flush=True)
    # The exceptional isolated pair is p=q=-r. A lawful transformation
    # gives the rational family recorded in the standalone input checker.
    pi = pi_matrix(U, V, B).subs({r: s.I, p: -s.I, q: -s.I, base.bs[0]: s.I*exceptional.t})
    derivative = s.diag(1, s.I, -1, -1)
    moved = (derivative*pi*derivative.T/s.I).subs({b: b/s.I, c: -c, d: -d}, simultaneous=True)
    base.zero(moved-exceptional.family())
    print('Fourth branch: exact projective/scalar match with the all-t K_vee family: PASS', flush=True)
    # One concise normal form simultaneously describes all four branches.
    pi = pi_matrix(U, V, B).subs({r: s.I, p: s.I*P, q: s.I*Q,
                                 base.bs[0]: s.I*exceptional.t})
    moved = (derivative*pi*derivative.T/s.I).subs(
        {b: b/s.I, c: -c, d: -d}, simultaneous=True).applyfunc(s.expand)
    delta_P = s.zeros(4)
    delta_Q = s.zeros(4)
    for ij, vp, vq in zip(engine.PAIRS,
            [0, 0, 0, a*c+a-b-s.Rational(2, 3), a*d+a/3, d],
            [0, 0, 0, -c+s.Rational(1, 3), a/3-b-d, -c]):
        delta_P[ij], delta_P[ij[::-1]] = vp, -vp
        delta_Q[ij], delta_Q[ij[::-1]] = vq, -vq
    base.zero(moved-exceptional.family()-(P+1)*delta_P-(Q+1)*delta_Q)
    exceptional.known.global_coefficients(moved, (P, Q, exceptional.t))
    base.zero([moved[2, 3]-exceptional.t+(Q+1)*c-(P+1)*d])
    for pv, qv in points:
        base.zero(base.jacobi(moved.subs({P: pv, Q: qv})))
        if (pv, qv) != (-1, -1):
            assert (pv+1, qv+1) != (0, 0)
    print('All four full normal families, both square-root signs, and three nonconstant-linear pure branches: PASS', flush=True)


def main():
    normalize_and_split(reduction())


if __name__ == '__main__':
    main()
