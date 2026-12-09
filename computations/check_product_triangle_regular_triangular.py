"""All triangular two-dimensional regular boundary pencils are covered.

2026-12-10 / v0.56. Exact QQ identities.  The full triangle Jacobi equations,
Lie derivative, and wedge are reused from the existing structural checkers.
Only rational constant pivots are used in the recorded linear eliminations;
no branch is discarded by dividing by a parameter.  Closed-point nilpotence
and geometric component membership are proved in the accompanying section.
"""
import sympy as s

import check_product_triangle_pure_reduction as tri
import check_product_triangle_one_boundary as ob

base = tri.base
a, b, c, d = base.coords
E, zero, comm = base.E, tri.zero, tri.comm
D = s.diag(1, 0, -1)
N, F = E(0, 1)+E(1, 2), E(0, 2)
CURVATURE = tri.curvature_coefficients()


def general_matrix(prefix):
    v = s.symbols(prefix+'0:8')
    return s.Matrix([[v[0], v[1], v[2]], [v[3], v[4], v[5]],
                     [v[6], v[7], -v[0]-v[4]]]), v


def flat(matrices):
    rule = {}
    for i, m in enumerate(matrices):
        entries = [m[1, 1]-m[0, 0], m[2, 2]-m[0, 0],
                   m[1, 0], m[2, 0], m[1, 2], m[2, 1], -m[0, 1], -m[0, 2]]
        rule.update(zip(base.xs[8*i:8*i+8], entries))
    return {ij: matrix.xreplace(rule).applyfunc(s.expand)
            for ij, matrix in CURVATURE.items()}


def cubics(matrices, polynomial):
    return [s.expand(ob.lie(matrices[k], polynomial)
                     + sum(co*ob.wedge(matrices[i], matrices[j])
                           for co, i, j in terms))
            for k, terms in enumerate(tri.BRACKETS)]


def coefficient(poly, i, j):
    return s.Poly(s.expand(poly), c, d).coeff_monomial(c**i*d**j)


def constant_pivots(expressions, variables):
    """Eliminate affine-linear unknowns using only nonzero rational pivots."""
    remaining = [s.expand(e) for e in expressions if s.expand(e) != 0]
    active, solved = list(variables), {}
    while True:
        pivot = None
        for i, expr in enumerate(remaining):
            for v in active:
                co = s.diff(expr, v)
                if co != 0 and not co.free_symbols:
                    pivot = i, v, co
                    break
            if pivot is not None:
                break
        if pivot is None:
            break
        i, v, co = pivot
        value = s.expand(v-remaining[i]/co)
        assert v not in value.free_symbols
        solved = {key: s.expand(val.subs(v, value)) for key, val in solved.items()}
        solved[v] = value
        remaining = [s.expand(expr.subs(v, value))
                     for j, expr in enumerate(remaining) if j != i]
        remaining = [expr for expr in remaining if expr != 0]
        active.remove(v)
    return solved, remaining


def linear_family(equations, variables, substitution, parameters):
    solved, residual = constant_pivots(equations, variables)
    assert not residual
    assert len(variables)-len(solved) == len(parameters)
    zero([expr.subs(substitution, simultaneous=True) for expr in equations])
    jac = s.Matrix([substitution[v] for v in variables]).jacobian(parameters)
    assert not set().union(*(x.free_symbols for x in jac))
    assert jac.rank() == len(parameters)


def ordered_boundary_coefficients():
    alpha, beta, gamma, delta, u, q, w, ell, z = s.symbols(
        'alpha beta gamma delta u q w ell z')
    P, R = alpha*E(0, 1)+beta*E(1, 2), gamma*E(0, 1)+delta*E(1, 2)
    Q, L, H = u*P+q*F, w*R+ell*F, D+w*P+u*R+z*F
    A, av = general_matrix('ab')
    K, _ = general_matrix('kb')
    S, _ = general_matrix('sb')
    matrices = [A, H, P, Q, R, S, K, L]
    ff, tt = flat(matrices), cubics(matrices, base.B)
    for ij in [(0, 0), (0, 1), (0, 2), (0, 3)]:
        zero(ff[ij])
    scalar = base.bs[5]-2*A[0, 0]-A[1, 1]
    zero([coefficient(tt[2], 0, 2)-beta*scalar,
          coefficient(tt[4], 0, 2)-delta*(scalar+2)])
    # The actual source inversion, with overall minus sign, exchanges endpoints.
    aa, bb = s.symbols('aa bb')
    U = a*A+P+b*R+a*a*K+a*b*L
    V = b*H+Q+a*S+a*b*K+b*b*L
    transformed = (-bb*U+aa*bb*V).subs({a: aa/bb, b: 1/bb}, simultaneous=True)
    zero(transformed.subs(aa, 0)+R+bb*P)
    # In the commuting pencil, the nonzero finite pole is genuine.
    t = s.symbols('t')
    zero([s.expand((beta+t*delta).subs(t, -alpha/gamma)
                   +(alpha*delta-beta*gamma)/gamma)])
    g = s.eye(3)+z*E(0, 1)
    zero(g*N*(s.eye(3)-z*E(0, 1))-N-z*F)
    print('Ordered coefficients, fixed-flag boundary identities and actual source inversion: PASS')


def noncommuting_case():
    t, u, q, w, ell, z, h, r, k, j, m, n = s.symbols('t u q w ell z h r k j m n')
    P, R, Q, L = E(0, 1), t*E(0, 1)+E(1, 2), u*E(0, 1)+q*F, w*(t*E(0, 1)+E(1, 2))+ell*F
    H = D+(u*t+w)*E(0, 1)+u*E(1, 2)+z*F
    general, av = general_matrix('ac')
    S, sv = general_matrix('sc')
    K, _ = general_matrix('kc')
    raw = cubics([general, H, P, Q, R, S, K, L], base.B)
    equations = ob.coefficients([raw[2], raw[4]])
    A = s.Matrix([[h+s.Rational(4, 3), 2*w-u*t+2*n, z+m],
                  [-2*r, -h-s.Rational(2, 3), -u-k], [0, 0, -s.Rational(2, 3)]])
    B = r*d+k*d*d+j*d**3+h*c*d+m*c*d*d+n*c*c*d+t*c**3/3
    sub = dict(zip(av, [A[0, 0], A[0, 1], A[0, 2], A[1, 0],
                        A[1, 1], A[1, 2], A[2, 0], A[2, 1]]))
    sub.update({v: coefficient(B, *s.Poly(mono, c, d).monoms()[0])
                for v, mono in zip(base.bs, base.monomials)})
    sub[q] = 0
    linear_family(equations, (*av, *base.bs, q), sub, (r, k, j, h, m, n))
    Q = u*E(0, 1)
    ff = flat([A, H, P, Q, R, S, K, L])
    zero([ff[1, 0][2, 1]-S[2, 0], ff[1, 1][1, 0]+S[2, 0]-2*r,
          ff[1, 1][2, 2]-S[2, 1], ff[1, 0][0, 0]+2*r*u+S[1, 0],
          ff[1, 0][0, 1]-S[0, 0]+S[1, 1]+(2*h+3)*u,
          ff[1, 1][1, 2]-S[0, 0]-2*S[1, 1]-(h-1)*u+k-2*r*z,
          ff[1, 0][0, 2]+k*u+S[1, 2]+u*u])
    ss, yy = s.symbols('ss yy')
    # Nilpotence of the upper triangular S forces its three diagonal entries zero.
    Su = ss*E(0, 1)+yy*F-h*u*u*E(1, 2)
    fu = flat([A.subs({r: 0, k: (h-1)*u}), H, P, Q, R, Su, K, L])
    zero([fu[2, 0][1, 2]+h*(h-1)*u*u])
    assert fu[2, 0][1, 2].subs(h, -s.Rational(3, 2)) == -15*u*u/4
    rule = {r: 0, k: 0, u: 0}
    matrices = [v.subs(rule) for v in [A, H, P, Q, R, ss*E(0, 1)+yy*F, K, L]]
    ff, tt = flat(matrices), cubics(matrices, B.subs(rule))
    zero([ff[2, 0][0, 1]+(2*h+3)*ss, ff[2, 0][0, 2]+(h+3)*yy,
          tt[5]-(2*h+1)*(ss*c*c*d+yy*c*d*d)])
    print('Noncommuting triangular pencil: full linear solution and Q=S=0 certificates: PASS')


def commuting_case():
    q, u, w, ell, h, z, r, k, j, m, n, x = s.symbols('q u w ell h z r k j m n x')
    P, R = F, N
    Q = (q-1)*E(0, 1)+q*E(1, 2)+u*F
    H, L = D+x*N+z*F, w*N+ell*F
    general, av = general_matrix('am')
    S, _ = general_matrix('sm')
    K, _ = general_matrix('km')
    raw = cubics([general, H, P, Q, R, S, K, L], base.B)
    A = s.Matrix([[h+1, 2*n-u, z+m+w], [-2*r, -h, -u-k], [0, 0, -1]])
    B = r*d+k*d*d+j*d**3+h*c*d+m*c*d*d+n*c*c*d
    sub = dict(zip(av, [A[0, 0], A[0, 1], A[0, 2], A[1, 0],
                        A[1, 1], A[1, 2], A[2, 0], A[2, 1]]))
    sub.update({v: coefficient(B, *s.Poly(mono, c, d).monoms()[0])
                for v, mono in zip(base.bs, base.monomials)})
    linear_family(ob.coefficients([raw[2], raw[4]]), (*av, *base.bs), sub, (r, k, j, h, m, n))
    ff = flat([A, H, P, Q, R, S, K, L])
    zero([ff[1, 0][2, 2]-S[2, 0], ff[1, 1][1, 0]-2*r+S[2, 0],
          ff[1, 2][1, 0]+K[2, 0], ff[1, 2][0, 0]+2*r*w+K[1, 0],
          ff[1, 2][2, 2]-K[2, 1], ff[1, 1][2, 2]-S[2, 1]-K[2, 0],
          ff[1, 1][1, 1]-2*r*x-S[1, 0]+S[2, 1],
          ff[1, 0][0, 1]+2*(h+1)*(q-1)+S[2, 1],
          ff[1, 0][1, 2]-(h-2)*q-2*r*u-S[1, 0]])
    # After the preceding equations and closed-point nilpotence, S and K
    # are strictly upper triangular. Check the complete remaining linear
    # equations, including the w=0 and two off-diagonal conclusions.
    s01, s02, s12, k01, k02, k12 = s.symbols('s01 s02 s12 k01 k02 k12')
    strictS = s01*E(0, 1)+s02*F+s12*E(1, 2)
    strictK = k01*E(0, 1)+k02*F+k12*E(1, 2)
    strict_flat = flat([A.subs(r, 0), H, P, Q, R, strictS, strictK, L])
    zero([strict_flat[1, 2][0, 1]-(1-2*h)*w])
    for qi, hi in [(0, -1), (1, 2)]:
        equations = [entry.subs({q: qi, h: hi})
                     for ij in [(1, 0), (1, 1), (1, 2)]
                     for entry in strict_flat[ij]]
        solved, residual = constant_pivots(equations, (w, x, k, n, s01, k01))
        assert not residual
        zero([solved[k]+hi*u, solved[n]+hi*u, solved[x]+u, solved[w],
              solved[s01]-(s12-2*m+3*hi*u*u+hi*z),
              solved[k01]-(k12+(hi-1)*ell)])
        assert 1-2*hi in [-3, 3]  # F12_01 forces w=0, by a constant pivot.
    ss, yy, vv, f = s.symbols('ss yy vv f')
    rule = {r: 0, k: -h*u, n: -h*u, x: -u, w: 0}
    A, B, H, L = [v.subs(rule, simultaneous=True) for v in [A, B, H, L]]
    S = (ss-2*m+3*h*u*u+h*z)*E(0, 1)+ss*E(1, 2)+yy*F
    K = (vv+(h-1)*ell)*E(0, 1)+vv*E(1, 2)+f*F
    matrices = [A, H, P, Q, R, S, K, L]
    ff, tt = flat(matrices), cubics(matrices, B)
    positive = {q: 1, h: 2}
    zero([ff[2, 1][1, 2].subs(positive)-3*vv,
          ff[2, 1][0, 1].subs(positive)+3*(ell+vv),
          ff[2, 1][0, 2].subs(positive)-2*ell*u-6*u*vv+f])
    negative = {q: 0, h: -1}
    zero([ff[2, 0][1, 2].subs(negative)+3*ss,
          coefficient(tt[0].subs(negative), 1, 2)+2*(2*m+3*u*u+z)])
    next_rule = {q: 0, h: -1, ss: 0, m: -(3*u*u+z)/2}
    zero([ff[2, 0][0, 2].subs(next_rule)+vv+2*yy,
          ff[2, 1][0, 1].subs(next_rule)-3*(-2*ell+vv),
          ff[2, 1][0, 2].subs(next_rule)-2*ell*u+3*u*vv-2*f])
    final_rule = {**next_rule, vv: 2*ell, yy: -ell, f: 2*ell*u,
                  j: ell+u*(u*u+z)/2}
    before_j = {key: value for key, value in final_rule.items() if key != j}
    zero([coefficient(tt[0].subs(before_j, simultaneous=True), 0, 3)
          -3*(-2*j+2*ell+u*u*u+u*z)/2])
    final_matrices = [v.subs(final_rule, simultaneous=True).applyfunc(s.expand) for v in matrices]
    final_B = s.expand(B.subs(final_rule, simultaneous=True))
    zero([v for mat in flat(final_matrices).values() for v in mat])
    zero(cubics(final_matrices, final_B))
    U = sum((base.source[i][0]*mat for i, mat in enumerate(final_matrices)), s.zeros(3))
    V = sum((base.source[i][1]*mat for i, mat in enumerate(final_matrices)), s.zeros(3))
    pi = base.bivector(U, V, final_B)
    pi[0, 1], pi[1, 0] = a*b, -a*b
    zero(base.jacobi(pi))
    quadratic = s.Matrix([[0, -s.Rational(1, 2), u/2],
                           [-s.Rational(1, 2), u, -(3*u*u+z)/4],
                           [u/2, -(3*u*u+z)/4, ell+u*(u*u+z)/2]])
    zero([quadratic.det()+ell/4])
    print('Commuting regular pencil: complete two-branch reduction, full exceptional family and secant determinant: PASS')


def main():
    ordered_boundary_coefficients()
    noncommuting_case()
    commuting_case()
    print('Every triangular two-dimensional regular boundary pencil is covered: PASS')


if __name__ == '__main__':
    main()
