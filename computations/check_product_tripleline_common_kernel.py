"""Complete the independent common-kernel highest input for a triple line.

2026-12-10 / v0.67. Exact QQ polynomial identities, no rank-two hypothesis.
The second pure cubic has a line factor.  Its zero and distinct-concurrent
cases are empty.  Its triple-line case has two normal families; the nonzero
nilpotent family lies in C_conc by an actual Poisson pencil.  The companion
check_product_tripleline_kernel_membership.py verifies that the six-parameter
zero-nilpotent family lies in K_s; this file retains its exact rank diagnostic.
"""
import sympy as s
import check_product_tripleline_regular_pencil as highest
import check_product_doubleline_regular as regular
import check_product_doubleline_kernel_completion as known
import inspect_product_candidate as diagnostic

base, tr = highest.base, highest.tr
a, b, c, d = base.coords
E, zero = base.E, highest.zero
m2, h5, r2, r3, r4, r5, s1, s2, s4, s5 = s.symbols(
    'm2 h5 r2 r3 r4 r5 s1 s2 s4 s5')
B1, B2, B3, B5, B6, B8 = (base.bs[i] for i in (1, 2, 3, 5, 6, 8))


def high_family():
    M = s.Matrix([[-B5+2*r3/3+s1/3, -2*B8+3*r4, m2],
                  [2*B1, B5-r3/3+s1/3, B2+s2],
                  [0, 0, -r3/3-2*s1/3]])
    H = s.Matrix([[-B5+r3/3-s1/3, -2*B8, -B6+r5],
                  [2*B1-3*s4/2, B5+r3/3+2*s1/3, h5],
                  [0, 0, -2*r3/3-s1/3]])
    R = s.Matrix([[-2*r4, 0, r2], [r3, r4, r5], [0, 0, r4]])
    S = s.Matrix([[-s4/2, s1, s2], [0, s4, s5], [0, 0, -s4/2]])
    P, pp = tr.general_matrix('p')
    Q, qq = tr.general_matrix('q')
    B = d*(B1+B2*d+B3*d*d+B5*c+B6*c*d+B8*c*c)
    return [M, H, P, Q, R, S, E(0, 2), E(1, 2)], B, (*pp, *qq)


def entries(M):
    return [M[0, 0], M[0, 1], M[0, 2], M[1, 0],
            M[1, 1], M[1, 2], M[2, 0], M[2, 1]]


def high_completeness(show=False):
    matrices, B, _ = high_family()
    unknown, variables = [], []
    for label in ('m', 'h', 'r', 's'):
        X, vs = tr.general_matrix(label)
        unknown.append(X)
        variables.extend(vs)
    M, H, R, S = unknown
    data = [M, H, s.zeros(3), s.zeros(3), R, S, E(0, 2), E(1, 2)]
    cc = highest.curvature(data)
    gamma = tr.cubics(data, base.B)
    equations = [q for ij in ((3, 0), (2, 1), (1, 2), (0, 3)) for q in cc[ij]]
    equations += tr.ob.coefficients(gamma[6:8])
    variables += list(base.bs)
    A, rhs = s.linear_eq_to_matrix(equations, variables)
    assert rhs == s.zeros(rhs.rows, 1)
    vector = s.Matrix(sum((entries(matrices[i]) for i in (0, 1, 4, 5)), [])
                      + [s.Poly(B, c, d).coeff_monomial(mon) for mon in base.monomials])
    parameters = (m2, h5, r2, r3, r4, r5, s1, s2, s4, s5,
                  B1, B2, B3, B5, B6, B8)
    zero(A*vector)
    assert vector.jacobian(parameters).rank() == 16 and A.rank() == 26
    if show:
        cert = highest.sparse.rank_certificate(A.tolist())
        print('Highest linear minor:', cert,
              'exact determinant', A.extract(cert[1], cert[2]).det(), flush=True)
    print('All highest equations: 42 variables, rank 26, full 16-dimensional kernel; B=d*q2: PASS', flush=True)


def complete_pq():
    matrices, B, variables = high_family()
    gamma = tr.cubics(matrices, B)
    equations = tr.ob.coefficients([gamma[i] for i in (0, 1, 4, 5)])
    A, rhs = s.linear_eq_to_matrix(equations, variables)
    rows = [0, 1, 2, 3, 4, 5, 7, 8, 9, 10, 13, 15, 16, 19, 21, 22]
    assert A.shape == (24, 16) and A[rows, :].det() == -1458
    values = A[rows, :].inv()*rhs[rows, :]
    rule = dict(zip(variables, map(s.expand, values)))
    return [M.subs(rule, simultaneous=True) for M in matrices], B, (A*values-rhs).applyfunc(s.expand)


def concurrent_exclusion():
    matrices, B, consistency = complete_pq()
    k = s.symbols('k', nonzero=True)
    rule = {B1: 0, B2: 0, B3: 0, B5: 0, B6: -k, B8: k}
    equations = [s.expand(q.subs(rule)/k) for q in consistency]
    A, rhs = s.linear_eq_to_matrix(equations, (r3, r4, s1, s4))
    assert A.rank() == 4 and rhs == s.zeros(rhs.rows, 1)
    rule.update({r3: 0, r4: 0, s1: 0, s4: 0})
    matrices = [M.subs(rule, simultaneous=True) for M in matrices]
    cc = highest.curvature(matrices)
    zero([cc[2, 0][0, 2]+2*k*s5,
          cc[0, 2][1, 2]+2*k*(h5-2*s2)/3])
    assert s.expand(cc[1, 0][0, 2].subs({s5: 0, h5: 2*s2})) == -3
    print('Second pure k*c*d*(c-d), every k!=0: full coefficient contradiction -3: PASS', flush=True)


def triple_family():
    matrices, B, consistency = complete_pq()
    rule = {B1: 0, B2: 0, B5: 0, B6: 0, B8: 0}
    zero(consistency.subs(rule, simultaneous=True))
    return [M.subs(rule, simultaneous=True) for M in matrices], B3*d**3


def triple_constraints():
    matrices, B = triple_family()
    cc, gamma = highest.curvature(matrices), tr.cubics(matrices, B)
    obstruction = s.Poly(gamma[2], c, d).coeff_monomial(d*d)
    delta = 2*r3*s1+9*r4*s4
    zero([obstruction-B3*((r3-s1)**2-18*r4*s4),
          cc[1, 0][0, 2]-obstruction-3*(B3*delta-2)/2])
    assert s.expand(cc[1, 0][0, 2].subs(B3, 0)) == -3
    print('Triple pure: beta!=0, beta*(r3+s1)^2=4 and nilpotent 2x2 residual: PASS', flush=True)


def source_target_action():
    matrices, B = triple_family()
    U = sum((base.source[i][0]*M for i, M in enumerate(matrices)), s.zeros(3))
    V = sum((base.source[i][1]*M for i, M in enumerate(matrices)), s.zeros(3))
    t = s.symbols('t', nonzero=True)
    N = s.Matrix([[r3-s1, 6*r4], [-3*s4, -r3+s1]])
    for g in (s.Matrix([[1, t], [0, 1]]), s.Matrix([[1, 0], [t, 1]]), s.diag(t, 1)):
        det = g.det()
        target = s.diag(1, 1, 1)
        target[:2, :2] = det*g
        old = g.inv()*s.Matrix([a, b])
        uu, vv = [((g[i, 0]*U+g[i, 1]*V)/det).subs(
            {a: old[0], b: old[1]}, simultaneous=True) for i in (0, 1)]
        uu = (target*uu*target.inv()).applyfunc(s.cancel)
        vv = (target*vv*target.inv()).applyfunc(s.cancel)
        RR, SS = uu.diff(b).subs({a: 0, b: 0}), vv.diff(a).subs({a: 0, b: 0})
        nnew = s.Matrix([[RR[1, 0]-SS[0, 1], 6*RR[1, 1]],
                        [-3*SS[1, 1], -RR[1, 0]+SS[0, 1]]])
        zero((nnew-g*N*g.inv()/det).applyfunc(s.cancel))
        zero([s.cancel(RR[1, 0]+SS[0, 1]-(r3+s1)/det),
              s.cancel(target.det()/det-det**2)])
        zero(uu.diff(a, 2)/2-E(0, 2))
        zero(vv.diff(b, 2)/2-E(1, 2))
    print('Actual simultaneous GL2: beta -> det(g)^2 beta; p -> p/det(g); N -> gNg^-1/det(g): PASS', flush=True)


def normal_family(nu):
    matrices, B = triple_family()
    rule = {B3: 1, r3: 1, s1: 1, r4: nu, s4: 0}
    return [M.subs(rule, simultaneous=True).applyfunc(s.expand) for M in matrices], d**3


def bivector(matrices, B):
    U = sum((base.source[i][0]*M for i, M in enumerate(matrices)), s.zeros(3))
    V = sum((base.source[i][1]*M for i, M in enumerate(matrices)), s.zeros(3))
    pi = base.bivector(U, V, B)
    pi[0, 1], pi[1, 0] = 1, -1
    return pi


def normal_completeness():
    zero_matrices, B = normal_family(0)
    zero(base.jacobi(bivector(zero_matrices, B)))
    nonzero_matrices, B = normal_family(1)
    gamma = tr.cubics(nonzero_matrices, B)
    zero([s.Poly(gamma[2], c, d).coeff_monomial(d**3)-3*(h5-2*s2),
          s.Poly(gamma[3], c, d).coeff_monomial(d**3)+9*s5])
    nonzero_matrices = [M.subs({h5: 2*s2, s5: 0}) for M in nonzero_matrices]
    zero(base.jacobi(bivector(nonzero_matrices, B)))
    print('N=0: six parameters; N!=0: h=2w,z=0, four parameters; all Jacobi identities: PASS', flush=True)
    return zero_matrices, nonzero_matrices


def concurrent_deformation(matrices):
    pi = bivector(matrices, d**3)
    t = s.symbols('t')
    f = b+s2
    h = (a-m2+3*r5)*f+2
    eta = s.zeros(4)
    for ij, q in zip(highest.sparse.PAIRS, [-f**3, -c*c*h, -c*d*h-c*f,
                                           -c*c*f*f, -c*d*f*f, c**3]):
        eta[ij], eta[ij[::-1]] = q, -q
    zero(base.jacobi(eta))
    zero(base.jacobi(pi+t*eta))
    known.global_coefficients(pi+t*eta, (m2, r2, r5, s2, t))
    U = sum((base.source[i][0]*M for i, M in enumerate(matrices)), s.zeros(3))
    V = sum((base.source[i][1]*M for i, M in enumerate(matrices)), s.zeros(3))
    U += t*(h*E(0, 1)-f*E(2, 1))
    V += t*f*f*E(0, 1)
    u, v = s.symbols('u v')
    old = {a: 1/u, b: v/u}
    uu = (-u*u*U.subs(old, simultaneous=True)).applyfunc(s.expand)
    vv = (u*V.subs(old, simultaneous=True)-u*v*U.subs(old, simultaneous=True)).applyfunc(s.expand)
    zero(uu.subs({u: 0, v: 0})+E(0, 2))
    zero(vv.subs({u: 0, v: 0})-E(0, 1)-s2*E(0, 2))
    pf = s.factor(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])
    q = (3*a*c+a*d*(m2-2*r5)+b*d*r2-3*b+c*(r2+3*r5)
         +d*(m2*r5+r2*s2-2*r5*r5-3)+m2-2*r5-3*s2)
    zero([pf+(b*d+c+d*s2)**2*q])
    print('Four-parameter family: global Poisson pencil to distinct concurrent pure; independent common-image center: PASS', flush=True)


def remaining_diagnostic(matrices):
    pi = bivector(matrices, d**3)
    parameters = (h5, m2, r2, r5, s2, s5)
    at = dict(zip(parameters, (1, 2, 3, 4, 5, 6)))
    point = regular.dictionary(pi.subs(at))
    values = highest.sparse.coordinates(point)
    result = diagnostic.inspect(values, linearization=True)
    assert result['mixed_rank'] == 8 and result['poisson_rank'] == 4
    ll = result['linearization']
    assert (ll['jacobi_rank'], ll['group_orbit_dimension'], ll['group_and_scale_orbit_dimension']) == (64, 14, 15)
    directions = [regular.dictionary(pi.diff(v).subs(at)) for v in parameters]
    assert diagnostic.exact_rank(highest.sparse.parameter_matrix(point, [point]+directions)) == 16
    print('Six-parameter K_s boundary, specified integer point only: J64/G14/Gscale15/family16, mixed8, rank4: PASS', flush=True)


def main(show=False):
    high_completeness(show)
    concurrent_exclusion()
    triple_constraints()
    source_target_action()
    six, four = normal_completeness()
    concurrent_deformation(four)
    remaining_diagnostic(six)
    print('Independent common-kernel highest input: full normal forms and Phi_1 membership; Phi_0 membership is checked in check_product_tripleline_kernel_membership.py.', flush=True)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
