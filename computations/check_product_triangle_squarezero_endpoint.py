"""A square-zero endpoint with L independent of P is already covered.

2026-12-10 / v0.57. Full triangle equations and all ten second-pure
coefficients are retained.  The only variable divisors are the explicitly
nonzero coefficient ell, and the case divisions n != 0 or v != 0.
Geometric coverage uses the existing Poisson-boundary and proportional
boundary theorems; no new component is asserted.
"""

import sympy as s

import check_product_triangle_regular_triangular as shared

base = shared.base
a, b, c, d = base.coords
E, zero = shared.E, shared.zero
F = E(0, 2)
ell = s.symbols('ell', nonzero=True)
h, x, z, alpha, beta, q, r, w, k, n, v = s.symbols(
    'h x z alpha beta q r w k n v')
b3, b6, b8, b9 = s.symbols('b3 b6 b8 b9')


def geometry_and_linear_reduction():
    t, q01, q02, q12 = s.symbols('t q01 q02 q12')
    central = s.Matrix([[t, q01, q02], [0, -2*t, q12], [0, 0, t]])
    zero(central*F-F*central)
    zero([s.trace(central**3)+6*t**3])
    zero(central.subs(t, 0)**2-q01*q12*F)
    zero([shared.ob.wedge(F, central.subs(t, 0))-q12*d**3])
    # The actual centralizer transformation removes the P coefficient of L.
    m = s.symbols('m')
    g = s.eye(3)+(m/ell)*E(1, 2)
    zero(g*F*g.inv()-F)
    zero(g*(ell*E(0, 1)+m*F)*g.inv()-ell*E(0, 1))
    central_L = s.Matrix([[t, k, n], [0, t, 0], [0, v, -2*t]])
    zero(central_L*E(0, 1)-E(0, 1)*central_L)
    zero([s.trace(central_L**3)+6*t**3])
    zero(central_L.subs(t, 0)**2-n*v*E(0, 1))

    y = s.symbols('y')
    A, av = shared.general_matrix('ap')
    H = s.Matrix([[h, x, z], [0, 1-2*h, y], [0, 0, h-1]])
    S, _ = shared.general_matrix('sp')
    Q = q*E(0, 1)+r*F+w*E(1, 2)
    K, L = k*E(0, 1)+n*F+v*E(2, 1), ell*E(0, 1)
    matrices = [A, H, F, Q, s.zeros(3), S, K, L]
    ff, tt = shared.flat(matrices), shared.cubics(matrices, base.B)
    equations = [entry/ell for entry in ff[1, 2]]
    equations += shared.ob.coefficients([tt[2], tt[7]/ell])
    expected_A, expected_H, expected_B = reduced_coefficients()
    substitution = dict(zip(av, [expected_A[0, 0], expected_A[0, 1],
                                expected_A[0, 2], expected_A[1, 0],
                                expected_A[1, 1], expected_A[1, 2],
                                expected_A[2, 0], expected_A[2, 1]]))
    substitution.update({co: shared.coefficient(expected_B, *s.Poly(mono, c, d).monoms()[0])
                         for co, mono in zip(base.bs, base.monomials)})
    substitution[y] = 0
    shared.linear_family(equations, (*av, *base.bs, y), substitution,
                         (alpha, beta, b3, b6, b8, b9))
    zero(expected_H*F-F*expected_H-F)
    print('Endpoint geometry, actual normalization of L and complete linear reduction: PASS')


def reduced_coefficients():
    A = s.Matrix([[3*h-s.Rational(2, 3), alpha, beta],
                  [0, -s.Rational(2, 3), 0],
                  [0, 0, -3*h+s.Rational(4, 3)]])
    H = s.Matrix([[h, x, z], [0, 1-2*h, 0], [0, 0, h-1]])
    B = (2-3*h)*c*d+b3*d**3+b6*c*d*d+b8*c*c*d+b9*c**3
    return A, H, B


def reduced_system():
    A, H, B = reduced_coefficients()
    S, sv = shared.general_matrix('s')
    Q = q*E(0, 1)+r*F+w*E(1, 2)
    K, L = k*E(0, 1)+n*F+v*E(2, 1), ell*E(0, 1)
    matrices = [A, H, F, Q, s.zeros(3), S, K, L]
    ff, tt = shared.flat(matrices), shared.cubics(matrices, B)
    zero([
        ff[2, 1][0, 0]+ell*S[1, 0], ff[1, 0][0, 0]+S[2, 0],
        ff[2, 0][0, 0]+alpha*S[1, 0]+beta*S[2, 0]+S[0, 0],
        ff[2, 0][1, 1]-alpha*S[1, 0]+S[1, 1]-v*w,
        ff[2, 1][2, 1]-ell*S[2, 0]-(6*h-3)*v,
        ff[1, 0][1, 2]-S[1, 0]-(1-3*h)*w,
        ff[1, 0][0, 1]+(3*h+1)*q+S[2, 1],
        ff[2, 1][0, 2]+ell*S[1, 2]-(4-6*h)*n,
        ff[2, 0][2, 1]-alpha*S[2, 0]-(3*h-3)*S[2, 1],
    ])
    zero([tt[2], tt[4], tt[7]])
    return S, sv, ff, tt


def two_dimensional_branches(S, sv, ff, tt):
    # v != 0 forces n=0, h=1/2; the listed nonzero constant pivots force Q=S=0.
    rule = {h: s.Rational(1, 2), n: 0, w: 0,
            sv[0]: 0, sv[3]: 0, sv[4]: 0, sv[5]: 0, sv[6]: 0}
    zero([ff[1, 0][0, 1].subs(rule)+5*q/2+sv[7],
          ff[2, 0][2, 1].subs(rule)+3*sv[7]/2,
          ff[1, 0][0, 2].subs(rule)+2*r])
    rule.update({q: 0, r: 0, sv[7]: 0})
    zero([ff[2, 0][0, 1].subs(rule)+5*sv[1]/2,
          ff[2, 0][0, 2].subs(rule)+2*sv[2]])
    # n != 0 and v=0 leave the two constant roots h=1/3,2/3.
    basic = {v: 0, sv[0]: 0, sv[3]: 0, sv[4]: 0, sv[6]: 0,
             sv[5]: (4-6*h)*n/ell}
    zero([ff[2, 0][1, 2].subs(basic)-(1-3*h)*(4-6*h)*n/ell])
    rule = {**basic, h: s.Rational(2, 3), w: 0, sv[5]: 0}
    zero([ff[1, 0][0, 1].subs(rule)+3*q+sv[7],
          ff[2, 0][2, 1].subs(rule)+sv[7],
          ff[1, 0][0, 2].subs(rule)+3*r])
    rule.update({q: 0, r: 0, sv[7]: 0})
    zero([ff[2, 0][0, 1].subs(rule)+3*sv[1],
          ff[2, 0][0, 2].subs(rule)+3*sv[2]])

    # All coefficients at h=1/3 are forced by the following constant pivots.
    third = {h: s.Rational(1, 3), v: 0, sv[0]: 0, sv[3]: 0,
             sv[4]: 0, sv[6]: 0, sv[5]: 2*n/ell, sv[7]: -2*q}
    zero([ff[2, 0][2, 1].subs(third, simultaneous=True)-4*q])
    third.update({q: 0, sv[7]: 0})
    zero([ff[2, 0][0, 1].subs(third, simultaneous=True)+2*sv[1],
          ff[3, 0][0, 2].subs(third, simultaneous=True)+2*k*n/ell])
    third.update({sv[1]: 0, k: 0})
    zero([ff[2, 0][0, 2].subs(third, simultaneous=True)+2*alpha*n/ell+sv[2],
          ff[1, 0][0, 2].subs(third, simultaneous=True)+alpha*w+r,
          ff[1, 1][0, 1].subs(third, simultaneous=True)+x,
          ff[1, 1][0, 2].subs(third, simultaneous=True)-beta+ell*w])
    # The entire remaining flat family is inconsistent with the cubics
    # when n != 0. There is no lost exceptional value of w.
    rule = {h: s.Rational(1, 3), v: 0, k: 0, q: 0, r: -alpha*w,
            x: 0, beta: ell*w, sv[0]: 0, sv[1]: 0,
            sv[2]: -2*alpha*n/ell, sv[3]: 0, sv[4]: 0,
            sv[5]: 2*n/ell, sv[6]: 0, sv[7]: 0}
    zero([entry.subs(rule, simultaneous=True) for mat in ff.values() for entry in mat])
    zero([tt[0].subs(rule, simultaneous=True)
          -((alpha-b8)*c*c*d+b3*d**3-2*b9*c**3),
          tt[1].subs(rule, simultaneous=True)
          -(-2*b3*d**3+(-b6-2*ell*w+z)*c*d*d+b9*c**3)])
    rule.update({b3: 0, b9: 0, b8: alpha, b6: z-2*ell*w})
    zero([tt[3].subs(rule, simultaneous=True)-2*d**3*(n/ell-ell*w*w),
          tt[5].subs(rule, simultaneous=True)+3*n*w*d**3])
    print('Two-dimensional (K,L): Q=S=0, or n!=0 contradiction from T3 and T5: PASS')


def zero_K_branch(S, sv, ff, tt):
    # If w != 0, h=1/3 and all the displayed coefficients are forced.
    rule = {h: s.Rational(1, 3), n: 0, v: 0, k: 0, q: 0,
            r: -alpha*w, x: 0, beta: ell*w,
            **{co: 0 for co in sv}, b3: 0, b9: 0, b8: alpha,
            b6: z-2*ell*w}
    zero([tt[3].subs(rule, simultaneous=True)+2*ell*w*w*d**3])
    # Hence w=0. The next identities eliminate q,r,S01,S02 by constant pivots.
    rule = {k: 0, n: 0, v: 0, w: 0, sv[0]: 0, sv[3]: 0,
            sv[4]: 0, sv[5]: 0, sv[6]: 0, sv[7]: -(3*h+1)*q}
    f = shared.coefficient(tt[3].subs(rule, simultaneous=True), 2, 1)
    g = ff[2, 0][2, 1].subs(rule, simultaneous=True)
    zero([f-(5-3*h)*q, g+3*(h-1)*(3*h+1)*q,
          g-(3*h+3)*f+12*q])
    rule.update({q: 0, sv[7]: 0})
    zero([shared.coefficient(tt[3].subs(rule, simultaneous=True), 1, 2)
          -ff[1, 0][0, 2].subs(rule, simultaneous=True)-3*r])
    rule[r] = 0
    zero([shared.coefficient(tt[5].subs(rule, simultaneous=True), 2, 1)
          -3*ff[2, 0][0, 1].subs(rule, simultaneous=True)-9*sv[1],
          2*shared.coefficient(tt[5].subs(rule, simultaneous=True), 1, 2)
          -3*ff[2, 0][0, 2].subs(rule, simultaneous=True)-9*sv[2]])
    print('K=0: w=0 and constant polynomial certificates force Q=S=0: PASS')


def main():
    geometry_and_linear_reduction()
    S, sv, ff, tt = reduced_system()
    two_dimensional_branches(S, sv, ff, tt)
    zero_K_branch(S, sv, ff, tt)
    print('Endpoint with L independent of P: proportional boundary or Poisson boundary: PASS')


if __name__ == '__main__':
    main()
