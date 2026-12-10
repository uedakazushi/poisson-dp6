"""Exhaust nonzero proportional centers in the concurrent-line chart.

2026-12-10 / v0.66. Python 3 + SymPy. No scratch inputs.
All six ordered P,N normal forms are retained. Only the regular parameter
kappa, explicitly assumed nonzero in that chart, is inverted. Homogeneous
target cubics are a necessary restriction on the still-unassigned pure
types; all other pure types have the previously proved memberships.
Closed-point consequences are not claims about radicality of the slice.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_order_two_pencil_tangent as base
import check_product_doubleline_regular as regular
import check_product_concurrent_pure_reduction as concurrent
import check_product_doubleline_kernel_completion as known

a, b, c, d = base.coords
x = base.xs
tau, kappa = s.symbols('m64 m65')
u, v, w = s.symbols('u v w')
E, engine = base.E, regular.engine
N = E(0, 1)
CASES = {'image': E(0, 2), 'kernel': E(2, 1),
         'regular': E(0, 2)+kappa*E(2, 1)}


def pi_matrix(U, V, B):
    pi = base.bivector(U, V, B)
    pi[0, 1], pi[1, 0] = a*(a-1), -a*(a-1)
    return pi


def target_field(M):
    z = M*s.Matrix([1, c, d])
    return s.Matrix([z[1]-c*z[0], z[2]-d*z[0]])


def target_wedge(M, T):
    return s.expand(s.det(s.Matrix.hstack(target_field(M), target_field(T))))


def specialize(data, rule, extra=()):
    U, V, B, free, eq = data
    return regular.polynomial_eliminate(*regular.row_reduce(
        U.subs(rule, simultaneous=True), V.subs(rule, simultaneous=True),
        B.subs(rule, simultaneous=True),
        [s.expand(q.subs(rule, simultaneous=True)) for q in list(eq)+list(extra)]))


def source_and_target_normalizations():
    # Two actual source projectivities generate the three boundary permutations.
    U, V = base.U, base.V
    flipped_U = U.subs(a, 1-a).applyfunc(s.expand)
    inverse_U = (-a*a*U.subs({a: 1/a, b: b/a}, simultaneous=True)).applyfunc(s.cancel)
    R, L = base.matrices[4], base.matrices[7]
    base.zero(flipped_U.diff(b).subs(a, 0)-R-L)
    base.zero(flipped_U.diff(a).diff(b)+L)
    base.zero(inverse_U.diff(b).subs(a, 0)+L)
    base.zero(inverse_U.diff(a).diff(b)+R)
    # Original A transforms to A; the flip also uses overall scale -1.
    old_A = a*(a-1)
    base.zero([-old_A.subs(a, 1-a)*(-1)-old_A,
               (-old_A/a**3).subs(a, 1/a)-old_A])
    z, lam, shift = s.symbols('z lam shift', nonzero=True)
    T = s.diag(1, 1, z)
    base.zero(T*N*T.inv()-N)
    for P, factor in [(E(0, 2), 1/z), (E(2, 1), z),
                      (E(1, 2), 1/z), (E(2, 0), z)]:
        base.zero(T*P*T.inv()-factor*P)
    Preg = E(0, 2)+kappa*E(2, 1)
    base.zero(Preg*Preg-kappa*N)
    Tscale = s.diag(lam**2, 1, z)
    scaled = Tscale*Preg*Tscale.inv()/lam
    base.zero(scaled*scaled-kappa*N)
    # The exceptional nilpencil has no rank-one nonzero member.
    alpha, beta = s.symbols('alpha beta')
    exotic = alpha*(E(0, 1)+E(1, 2))+beta*(E(1, 0)-E(2, 1))
    assert exotic.extract([0, 1], [1, 2]).det() == alpha**2
    assert exotic.extract([1, 2], [0, 1]).det() == -beta**2
    print('Actual boundary permutations, centralizer scales and retained regular invariant kappa: PASS', flush=True)


def zero_P_chart():
    # P=0: F01 and the P-cubic give [Q,N]=-N and Q wedge N=0.
    Q = base.matrices[3]
    equations = list(Q*N-N*Q+N)+base.coeffs([target_wedge(Q, N)], (c, d))
    answer = dict(zip(x[24:32], next(iter(s.linsolve(equations, x[24:32])))))
    H = s.diag(-2, 1, 1)/3
    base.zero(Q.subs(answer, simultaneous=True)-H+x[30]*N+x[31]*E(0, 2))
    T = s.eye(3)+x[30]*N+x[31]*E(0, 2)
    base.zero(T*N*T.inv()-N)
    base.zero(T*Q.subs(answer, simultaneous=True)*T.inv()-H)
    C = base.matrices[0]
    D = H*C-C*H
    rule = dict(zip(x[:8], next(iter(s.linsolve(list(D*N-N*D), x[:8])))))
    D = D.subs(rule, simultaneous=True)
    assert D[1:, :] == s.zeros(2, 3) and D[0, 0] == 0
    assert target_wedge(D, H) == 0
    # Lie_H B=0 is precisely homogeneity of degree two.
    lie = c*s.diff(base.B, c)+d*s.diff(base.B, d)-2*base.B
    for (i, j), coefficient in s.Poly(lie, c, d).terms():
        assert s.expand(coefficient-(i+j-2)*s.Poly(base.B, c, d).coeff_monomial(c**i*d**j)) == 0
    matrices = [C.subs(rule, simultaneous=True), D, s.zeros(3), H, N,
                base.matrices[5], base.matrices[6], tau*N]
    cubics = concurrent.cubic_equations(matrices, base.B)
    base.zero([cubics[3]-lie])
    zero_cubics = concurrent.cubic_equations(matrices, s.S.Zero)
    base.zero([zero_cubics[4]+target_wedge(matrices[0], N),
               zero_cubics[7]-target_wedge(N, matrices[6]),
               zero_cubics[0]+target_wedge(N, matrices[5])])
    # The three-dimensional subspace whose projective fields are radial.
    field_rule = dict(zip(x[:8], next(iter(s.linsolve(
        base.coeffs([target_wedge(C, N)], (c, d)), x[:8])))))
    radial = C.subs(field_rule, simultaneous=True)
    assert radial[1, 0] == radial[2, 0] == radial[1, 2] == radial[2, 1] == 0
    assert radial[1, 1] == radial[2, 2]
    coeff = s.symbols('r0:6')
    X = coeff[0]*H+coeff[1]*N+coeff[2]*E(0, 2)
    Y = coeff[3]*H+coeff[4]*N+coeff[5]*E(0, 2)
    assert target_wedge(X, Y) == 0
    print('P=0: lawful radial Q normalization, homogeneous quadratic B; B=0 has Pfaffian zero: PASS', flush=True)


def raw_matrices(P):
    rule = {}
    for index, M in [(2, P), (4, N), (7, tau*N)]:
        rule.update(s.solve(list(base.matrices[index]-M), x[8*index:8*index+8]))
    return rule, [M.subs(rule, simultaneous=True) for M in base.matrices]


def full_equations(matrices):
    flat = concurrent.curvature_coefficients(matrices)
    return ([s.expand(q) for F in flat.values() for q in F if q]
            +base.coeffs(concurrent.cubic_equations(matrices, base.B), (c, d)))


def noncommuting_contradictions():
    for name, P in [('E12', E(1, 2)), ('E20', E(2, 0))]:
        _, matrices = raw_matrices(P)
        eq = full_equations(matrices)
        if name == 'E20':
            flat = concurrent.curvature_coefficients(matrices)
            cubic = concurrent.cubic_equations(matrices, base.B)[2]
            base.zero([flat[0, 1][0, 1]-(1-x[24]),
                       flat[0, 0][2, 0]-(x[25]+1),
                       s.Poly(cubic, c, d).coeff_monomial(c*c*d)-x[25]+x[24]])
        steps = []
        for step in range(12):
            eq = sorted(set(map(s.expand, eq))-{s.S.Zero}, key=s.default_sort_key)
            variables = sorted(set().union(*(q.free_symbols for q in eq)), key=str)
            linear = [q for q in eq if not q.free_symbols or s.Poly(q, *variables).total_degree() <= 1]
            steps.append((len(variables), len(eq)))
            A, rhs = s.linear_eq_to_matrix(linear, variables)
            answer = s.linsolve((A, rhs), variables)
            if answer == s.EmptySet:
                rank_A = DomainMatrix.from_Matrix(A).convert_to(s.QQ).rank()
                rank_aug = DomainMatrix.from_Matrix(A.row_join(rhs)).convert_to(s.QQ).rank()
                assert rank_aug == rank_A+1
                if name == 'E12':
                    assert steps == [(51, 136), (26, 88), (19, 54), (11, 23)]
                    assert -s.Rational(3, 4) in linear
                print(f'P={name}: explicit inconsistent linear system; stages {steps}, '
                      f'ranks {rank_A}/{rank_aug}: PASS', flush=True)
                break
            assert linear
            rule = {var: value for var, value in zip(variables, next(iter(answer))) if var != value}
            assert rule
            eq = [q.subs(rule, simultaneous=True) for q in eq]
        else:
            raise AssertionError('The noncommuting chart was not excluded.')


def coefficient_chart(name):
    rule, matrices = raw_matrices(CASES[name])
    flat = concurrent.curvature_coefficients(matrices)
    unknown = x[8:16]+x[24:32]
    equations = [q for ij in [(0, 0), (0, 1), (0, 2)] for q in flat[ij]]
    answer = s.linsolve(equations, unknown)
    assert answer != s.EmptySet
    rule.update(dict(zip(unknown, next(iter(answer)))))
    matrices = [M.subs(rule, simultaneous=True).applyfunc(s.expand) for M in base.matrices]
    U, V = base.U.subs(rule, simultaneous=True), base.V.subs(rule, simultaneous=True)
    equations = full_equations(matrices)
    z = s.symbols('z')
    for M in [matrices[6]+z*matrices[7],
              matrices[2]+matrices[0]+matrices[6]+z*(matrices[4]+matrices[7])]:
        for power in [2, 3]:
            equations += s.Poly(s.expand(s.trace(M**power)), z).all_coeffs()
    data = regular.polynomial_eliminate(*regular.row_reduce(U, V, base.B, equations))
    assert (len(data[3]), len(data[4])) == {'image': (15, 40), 'kernel': (12, 17), 'regular': (12, 23)}[name]
    B = s.Poly(data[2], c, d)
    assert all(i+j >= 2 for i, j in B.monoms())
    print(f'P={name}: all coefficients -> {len(data[3])} variables/{len(data[4])} equations; B has order>=2: PASS', flush=True)
    return data


def homogeneous_image(data):
    low = [co for (i, j), co in s.Poly(data[2], c, d).terms() if i+j < 3]
    assert set(low) == {x[24]+x[5]-1, 2*x[1], -x[4]}
    out = specialize(data, {}, low)
    assert (len(out[3]), len(out[4])) == (11, 17)
    assert tau*tau+tau in out[4]
    assert x[5]*x[5]-x[5] in out[4]
    print('Image homogeneous core: tau(tau+1)=0 and m5(m5-1)=0: PASS', flush=True)


def homogeneous_kernel(data):
    rule = {x[40]: x[41]-2*x[5]+tau-2}
    assert s.Poly(data[2], c, d).coeff_monomial(c*c) == x[40]-x[41]+2*x[5]-tau+2
    eq = sorted(set(s.factor(q.subs(rule, simultaneous=True)) for q in data[4])-{s.S.Zero}, key=s.default_sort_key)
    variables = [tau, x[41], x[5], x[25], x[7]]
    small = [q for q in eq if q.free_symbols <= set(variables)]
    assert len(small) == 11
    expected = [2*tau+x[41]+1, x[41]**2-1, x[5]+1, x[25], x[7]+1]
    assert list(s.groebner(small, *variables, domain=s.QQ)) == list(s.groebner(expected, *variables, domain=s.QQ))
    print('Kernel homogeneous five-variable/eleven-equation core: exact displayed Groebner ideal: PASS', flush=True)


def homogeneous_regular(data):
    assert base.bs[3]*kappa in data[4]
    quadratic = s.Poly(data[2], c, d).coeff_monomial(c*c)
    base.zero([quadratic+kappa*base.bs[6]-2*kappa*x[41]+kappa*x[7]-2*kappa-2])
    relation = kappa*(-2*base.bs[6]-x[41]+tau+2*x[7]-2)
    assert s.expand(relation) in data[4]
    rule = {base.bs[3]: 0, base.bs[6]: 2*x[41]-x[7]+2+2/kappa,
            tau: 5*x[41]-4*x[7]+6+4/kappa}
    eq = sorted(set(s.factor(q.subs(rule, simultaneous=True)) for q in data[4])-{s.S.Zero}, key=s.default_sort_key)
    small = [s.fraction(q)[0] for q in eq if q.free_symbols <= {kappa, x[41], x[7]}]
    inverse = s.symbols('ki')
    variables = [inverse, kappa, x[41], x[7]]
    actual = s.groebner(small+[inverse*kappa-1], *variables, domain=s.QQ)
    expected = s.groebner([inverse+x[7]-1, kappa+x[7]-1,
                           2*x[41]-3*x[7]+4, x[7]*(x[7]-2)], *variables, domain=s.QQ)
    assert list(actual) == list(expected)
    for z, h, k, tt in [(0, -2, 1, 0), (2, 1, -1, -1)]:
        base.zero([rule[tau].subs({x[7]: z, x[41]: h, kappa: k})-tt,
                   rule[base.bs[6]].subs({x[7]: z, x[41]: h, kappa: k})])
    print('Regular homogeneous core: only kappa inverted; exact two-point ideal, tau=0 or -1: PASS', flush=True)


def rho_family():
    U = s.Matrix([[0, -a*w+b, 1], [0, 0, 0], [0, 1-a, 0]])
    V = s.Matrix([[4*a/3-1, a*u+a*v*w-a*w*w-b*v+b*w-u, -a*v+w],
                  [0, 1-2*a/3, 0], [0, -b+w, -2*a/3]])
    return pi_matrix(U, V, s.S.Zero)


def sigma_family():
    U = s.Matrix([[0, -a*w+b, a], [0, 0, 0], [0, 1-a, 0]])
    V = s.Matrix([[2*a/3-s.Rational(1, 3), a*v*w+a*u-b*v-u, -a*v],
                  [0, s.Rational(2, 3)-a/3, 0], [0, -b+w, -a/3-s.Rational(1, 3)]])
    return pi_matrix(U, V, s.S.Zero)


def tau_zero_image(data):
    for z in [0, 1]:
        rule = {x[1]: 0, x[4]: 0, x[24]: 1-z, x[5]: z, tau: 0}
        out = specialize(data, rule)
        if z == 0:
            assert out[4] == [] and out[2] == 0
            pi = pi_matrix(*out[:3])
            assert s.expand(-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]) == 0
            continue
        expected = [x[7]**2-x[7], x[7]**3-x[7], x[30]*x[7]-2*x[30]]
        assert set(out[4]) == set(expected)
        for j, family in [(0, rho_family()), (1, sigma_family())]:
            final = specialize(out, {x[7]: j, x[30]: 0})
            assert final[4] == [] and final[2] == 0
            pi = pi_matrix(*final[:3])
            # a'=1-a,b'=b-m6, with overall scale -1.
            derivative = s.diag(-1, 1, 1, 1)
            moved = (-derivative*pi*derivative.T).subs(
                {a: 1-a, b: b+x[6]}, simultaneous=True).applyfunc(s.expand)
            parameters = {u: -x[46]-x[6]*x[31],
                          v: -x[31]-(1-j)*x[6], w: -x[6]}
            base.zero(moved-family.subs(parameters, simultaneous=True))
    print('tau=0 image: rank-two branch or exact full-parameter rho/sigma via lawful source projectivity: PASS', flush=True)


def tau_zero_kernel(data):
    rule = {x[25]: 0, x[5]: -1, x[7]: -1, tau: 0, x[41]: -1, x[40]: -1}
    base.zero([data[2].subs(rule, simultaneous=True)
               -c*c*(base.bs[9]*c+(x[6]-x[29])*d)])
    # The complete linear elimination actually already forces B=0 and
    # m29=m6.  The proof's pure-type split is a weaker valid alternative.
    final = specialize(data, rule)
    assert final[4] == [] and final[2] == 0
    base.zero(pi_matrix(*final[:3])-sigma_family().subs(
        {u: x[30], v: x[14], w: x[6]}, simultaneous=True))
    print('tau=0 kernel: double-line pure part or exact all-parameter sigma family: PASS', flush=True)


def tau_zero_regular(data):
    rule = {base.bs[3]: 0, base.bs[6]: 0, kappa: 1, x[41]: -2, x[7]: 0, tau: 0}
    final = specialize(data, rule)
    assert final[4] == [] and final[2] == 0
    base.zero(pi_matrix(*final[:3])-rho_family().subs(
        {u: x[30], v: x[47], w: x[6]}, simultaneous=True))
    print('tau=0 regular: exact all-parameter rho family: PASS', flush=True)


def certificate(M, rank, value=None, show=False):
    assert DomainMatrix.from_Matrix(M).convert_to(s.QQ).rank() == rank
    denominator = s.ilcm(*[s.denom(q) for q in M])
    result = engine.rank_certificate([[int(denominator*q) for q in row] for row in M.tolist()])
    assert result[0] == rank
    if value is not None:
        assert result[3] == value
    if show:
        print('certificate:', result)
    return result[3]


def membership_families(show=False):
    rho, sigma = rho_family(), sigma_family()
    for pi in [rho, sigma]:
        base.zero(base.jacobi(pi))
        known.global_coefficients(pi, (u, v, w))
    p0 = rho.subs({u: 0, v: 0, w: 0})
    delta = s.zeros(4)
    for ij, value in zip(engine.PAIRS, [a*b, b*c*d, d*(a+b*d), -2*b*c, -b*d, 0]):
        delta[ij], delta[ij[::-1]] = value, -value
    parameter = s.symbols('parameter')
    pencil = p0+parameter*delta
    base.zero(base.jacobi(pencil))
    known.global_coefficients(pencil, (parameter,))
    base.zero([pencil[0, 1]-a*(a-1+parameter*b)])
    point = regular.dictionary(p0)
    J = s.Matrix(engine.derivative_matrix(point))
    D = s.Matrix(engine.parameter_matrix(point, [point, regular.dictionary(delta)]))
    assert J*D == s.zeros(J.rows, D.cols)
    certificate(J, 68, 90, show)
    certificate(D, 16, 93, show)
    certificate(s.Matrix(engine.parameter_matrix(point, [point])), 15)

    p0 = sigma.subs({u: 0, v: 0, w: 0})
    eta = s.zeros(4)
    for ij, value in zip(engine.PAIRS, [b**3, -a*(a-b*d-1), -b*(a-1), -b*(a-b*d-1), -b*b, 0]):
        eta[ij], eta[ij[::-1]] = value, -value
    pencil = p0+parameter*eta
    base.zero(base.jacobi(pencil))
    known.global_coefficients(pencil, (parameter,))
    base.zero([pencil[0, 1]-a*a+a-parameter*b**3, pencil[2, 3]])
    pf = -pencil[0, 2]*pencil[1, 3]+pencil[0, 3]*pencil[1, 2]
    assert s.expand(pf.subs({a: 0, b: 0, c: 1, d: 0})) == 1
    J = s.Matrix(engine.derivative_matrix(regular.dictionary(p0)))
    certificate(J, 65, 15, show)
    print('Universal rho/sigma and membership pencils; rho J68/D16 minors90/93, sigma J65 minor15: PASS', flush=True)


def main(show=False):
    source_and_target_normalizations()
    zero_P_chart()
    noncommuting_contradictions()
    image = coefficient_chart('image')
    homogeneous_image(image)
    tau_zero_image(image)
    kernel = coefficient_chart('kernel')
    homogeneous_kernel(kernel)
    tau_zero_kernel(kernel)
    regular_data = coefficient_chart('regular')
    homogeneous_regular(regular_data)
    tau_zero_regular(regular_data)
    membership_families(show)
    print('All nonzero proportional-center Poisson closed points are assigned: PASS', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
