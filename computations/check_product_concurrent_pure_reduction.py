"""Full concurrent-pure Jacobi reduction and nonparabolic common-image slice.

2026-12-10 / v0.64.  Python 3 + SymPy, exact rational identities only.
The first pure coefficient is a(a-1), projectively equivalent to ab(a-b).
No mixed coefficient or second-pure coefficient is suppressed in the first
check.  Later checks concern the explicitly stated common-image slice.
"""
import sympy as s
import check_product_order_two_pencil_tangent as base
from check_product_triangle_pure_reduction import BRACKETS, comm, field

a, b, c, d = base.coords


def zero(expressions):
    assert all(s.cancel(q) == 0 for q in expressions)


def curvature_coefficients(matrices=base.matrices):
    C, D, P, Q, R, S, K, L = matrices
    return {
        (0, 0): comm(Q, P)+P,
        (1, 0): comm(Q, C)+comm(S, P)-D-2*P,
        (2, 0): comm(Q, K)+comm(S, C)-C+D-2*K,
        (3, 0): comm(S, K)+K,
        (0, 1): comm(Q, R)+comm(D, P)+R,
        (1, 1): comm(Q, L)+comm(S, R)+comm(D, C)+comm(K, P)-2*L-2*R,
        (2, 1): comm(S, L)+comm(D, K)+comm(K, C)+L,
        (0, 2): comm(D, R)+comm(L, P),
        (1, 2): comm(D, L)+comm(K, R)+comm(L, C),
        (0, 3): comm(L, R),
    }


def cubic_equations(matrices, pure):
    fields = [field(M) for M in matrices]
    answer = []
    for k, entries in enumerate(BRACKETS):
        p, q = fields[k]
        value = (p*s.diff(pure, c)+q*s.diff(pure, d)
                 -(s.diff(p, c)+s.diff(q, d))*pure)
        value += sum(coefficient*s.det(s.Matrix.hstack(fields[i], fields[j]))
                     for coefficient, i, j in entries)
        answer.append(s.expand(value))
    return answer


def exact_jacobi_system():
    U, V = base.U, base.V
    cc = curvature_coefficients()
    curvature = a*(a-1)*(U.diff(a)+V.diff(b))-(2*a-1)*U+comm(V, U)
    zero(curvature-sum((a**i*b**j*M for (i, j), M in cc.items()), s.zeros(3)))
    cubics = cubic_equations(base.matrices, base.B)
    assert all(s.Poly(q, c, d).total_degree() <= 3 for q in cubics)
    pi = base.bivector(U, V)
    pi[0, 1], pi[1, 0] = a*(a-1), -a*(a-1)
    jacobi = base.jacobi(pi)
    zero(s.Matrix(jacobi[:2])-field(curvature))
    zero([jacobi[2]-sum(base.source[k][0]*cubics[k] for k in range(8)),
          jacobi[3]-sum(base.source[k][1]*cubics[k] for k in range(8))])
    print('Full 64+10 Jacobi system: ten matrices and eight cubics PASS', flush=True)


def boundary_identities():
    C, D, P, Q, R, S, K, L = base.matrices
    cc = curvature_coefficients()
    z = s.symbols('z')
    n0, h0 = P+z*R, Q+z*D+z*z*L
    n1, h1 = P+C+K+z*(R+L), Q+S+z*(D+K)+z*z*L
    ni, hi = K+z*L, S+z*(D-C)-z*z*R
    zero(comm(h0, n0)+n0-sum((z**j*M for (i, j), M in cc.items() if i == 0), s.zeros(3)))
    zero(comm(h1, n1)-n1-sum((z**j*M for (i, j), M in cc.items()), s.zeros(3)))
    zero(comm(hi, ni)+ni-cc[3, 0]-z*cc[2, 1]-z*z*cc[1, 2]-z**3*cc[0, 3])
    u, v = s.symbols('u v')
    uu = (-u*u*base.U.subs({a: 1/u, b: v/u}, simultaneous=True)).applyfunc(s.expand)
    vv = (u*base.V.subs({a: 1/u, b: v/u}, simultaneous=True)
          -u*v*base.U.subs({a: 1/u, b: v/u}, simultaneous=True)).applyfunc(s.expand)
    zero(uu.subs(u, 0)+K+v*L)
    zero(vv.subs(u, 0)-S-v*(D-C)+v*v*R)
    # A becomes u(u-1) in this chart; no nonzero constant was divided out.
    assert s.expand(-u**3*((1/u)*(1/u-1))-u*(u-1)) == 0
    print('Three boundary commutator identities and the concurrent-point pair PASS', flush=True)


def common_image_family(t, u, v, p, q, n):
    E = base.E
    C = s.Matrix([[0, -u, -v], [0, -t, 0], [0, 0, t]])
    D = s.Matrix([[-t, -p, -q], [0, 0, 0], [0, 0, t]])
    P = s.Matrix([[0, -v+1/t, 0], [0, 0, 0], [0, t, 0]])
    K = s.Matrix([[0, 0, -u+1/t], [0, 0, -t], [0, 0, 0]])
    Q = s.Matrix([
        [t*(2*q-v)/3, -n+p*v-q*u+u*v+(u+v)/t-2/t**2,
         (t*v-1)*(q*t-t*v+1)/t**2],
        [0, t*(2*v-q)/3, 0],
        [-t**2, t*u-1, -t*(q+v)/3]])
    S = s.Matrix([
        [-t*(2*p-u)/3, (p*t-1)*(t*u-1)/t**2, -n],
        [t**2, t*(p-2*u)/3, t*v-1],
        [0, 0, t*(p+u)/3]])
    return [C, D, P, Q, E(0, 1), S, K, E(0, 2)]


def _linear_reduce(equations, matrices):
    variables = sorted(set().union(*(q.free_symbols for q in equations)), key=str)
    linear = [q for q in equations if s.Poly(q, *variables).total_degree() <= 1]
    if not linear:
        return equations, matrices
    solution = next(iter(s.linsolve(linear, variables)))
    rule = dict(zip(variables, solution))
    equations = list(dict.fromkeys(s.expand(q.subs(rule, simultaneous=True)) for q in equations))
    matrices = [M.subs(rule, simultaneous=True).applyfunc(s.expand) for M in matrices]
    return [q for q in equations if q], matrices


def _substitute(equations, matrices, rule):
    equations = [s.cancel(q.subs(rule, simultaneous=True)).as_numer_denom()[0] for q in equations]
    matrices = [M.subs(rule, simultaneous=True).applyfunc(s.cancel) for M in matrices]
    return list(dict.fromkeys(q for q in equations if q)), matrices


def common_image_elimination():
    """Reversible row elimination, inverting only x and then m9.

    The nilpotent-pencil equations and the zero eigenvalue on the preserved
    line are closed-point consequences proved in the accompanying text.
    No radical or scheme-theoretic conclusion is inferred from them.
    """
    M, E = base.matrices, base.E
    fixed = next(iter(s.linsolve(list(M[4]-E(0, 1))+list(M[7]-E(0, 2)), base.xs)))
    matrices = [X.subs(dict(zip(base.xs, fixed)), simultaneous=True) for X in M]
    equations = [s.expand(q) for F in curvature_coefficients(matrices).values() for q in F if q]
    z = s.symbols('z')
    for A, B in [(matrices[2], matrices[4]), (matrices[6], matrices[7]),
                 (matrices[2]+matrices[0]+matrices[6], matrices[4]+matrices[7])]:
        N = A+z*B
        for invariant in [s.trace(N*N), s.trace(N*N*N)]:
            equations += s.Poly(s.expand(invariant), z).all_coeffs()
    equations = list(dict.fromkeys(q for q in equations if q))
    for _ in range(3):
        equations, matrices = _linear_reduce(equations, matrices)
    # These four matrices preserve e0 already before any localization.
    zero([matrices[i][j, 0] for i in [0, 1, 2, 6] for j in [1, 2]])
    x = base.xs[42]
    zero([matrices[3][1, 0], matrices[3][2, 0]+x,
          matrices[5][1, 0]-x, matrices[5][2, 0]])
    equations += [matrices[2][0, 0], matrices[6][0, 0],
                  (matrices[2]+matrices[0]+matrices[6])[0, 0]]
    for _ in range(5):
        divided = []
        for q in equations:
            q = s.expand(q)
            if not q:
                continue
            power = min(monomial[0] for monomial, _ in s.Poly(q, x).terms())
            divided.append(s.cancel(q/x**power))
        equations, matrices = _linear_reduce(divided, matrices)
    w = base.xs[9]
    assert any(s.expand(q-(x-w*w/4)) == 0 or s.expand(q+(x-w*w/4)) == 0 for q in equations)
    equations, matrices = _substitute(equations, matrices, {x: w*w/4})
    # x!=0 implies w!=0.  Retain exactly the six advertised free variables.
    retained = {base.xs[i] for i in [9, 6, 7, 14, 15, 47]}
    for _ in range(40):
        variables = sorted(set().union(*(q.free_symbols for q in equations))-retained, key=str)
        pivot = None
        for variable in variables:
            for q in equations:
                coefficient = s.diff(q, variable)
                if (not coefficient or variable in coefficient.free_symbols
                        or coefficient.free_symbols-{w}):
                    continue
                if len(s.Poly(coefficient, w).terms()) != 1:
                    continue
                pivot = {variable: s.cancel(variable-q/coefficient)}
                break
            if pivot:
                break
        if not pivot:
            break
        equations, matrices = _substitute(equations, matrices, pivot)
    assert not equations, equations
    t = s.symbols('t', nonzero=True)
    u, v, p, q, n = s.symbols('u v p q n')
    rename = {base.xs[9]: 2*t, base.xs[6]: u, base.xs[7]: v,
              base.xs[14]: p, base.xs[15]: q, base.xs[47]: n}
    for obtained, expected in zip(matrices, common_image_family(t, u, v, p, q, n)):
        zero(obtained.subs(rename)-expected)
    print('Common-image nonparabolic necessity: localization only at x=t^2 != 0 PASS', flush=True)


def common_image_poisson_and_unique_pure():
    t = s.symbols('t', nonzero=True)
    u, v, p, q, n = s.symbols('u v p q n')
    matrices = common_image_family(t, u, v, p, q, n)
    zero(q for F in curvature_coefficients(matrices).values() for q in F)
    cubics = cubic_equations(matrices, base.B)
    equations = [coefficient for cubic in cubics for coefficient in s.Poly(cubic, c, d).coeffs()]
    solution = s.solve(equations, base.bs, dict=True)
    assert len(solution) == 1 and set(solution[0]) == set(base.bs)
    pure = s.factor(base.B.subs(solution[0]))
    assert pure == c*d*(c+d)/t
    zero(q.subs(solution[0]) for q in cubics)
    # Uniqueness holds for every value of the other five parameters:
    # L_R Delta=L_L Delta=0 first forces Delta to be homogeneous of degree 3,
    # and L_C has the four nonzero weights t(3-2i), i=0,1,2,3, on that space.
    for i in range(4):
        monomial = c**i*d**(3-i)
        fp, fq = field(matrices[0])
        derivative = fp*s.diff(monomial, c)+fq*s.diff(monomial, d)
        derivative -= (s.diff(fp, c)+s.diff(fq, d))*monomial
        zero([derivative-t*(3-2*i)*monomial])
    print('Six-parameter slice: universal full Jacobi and unique B=cd(c+d)/t PASS', flush=True)


def known_smooth_point():
    # The already certified C_conc point h=3,q=0, with a=(x+1)/2 and scale -1/2.
    x = 2*a-1
    uf = s.Matrix([(x+c)**2/4, ((x+c)*(b+d)+x*c+1)/4])
    vf = s.Matrix([((x+c)*(b+d)-x*c-1)/2,
                   ((b+d)**2-3*(x*d-b*c)-4)/2])
    equations = []
    for value in list(uf-field(base.U))+list(vf-field(base.V)):
        equations += s.Poly(value, a, b, c, d).coeffs()
    solution = next(iter(s.linsolve(equations, base.xs)))
    matrices = [M.subs(dict(zip(base.xs, solution))) for M in base.matrices]
    g = s.Matrix([[0, 0, 2], [0, 4, 2], [1, 0, 0]])
    matrices = [g.inv()*M*g for M in matrices]
    expected = common_image_family(s.Rational(-1, 2), -2, -1, -6, -3, 0)
    for obtained, wanted in zip(matrices, expected):
        zero(obtained-wanted)
    # Old target coordinates are (2*c+d)/d and 1/(2*d).
    old_c, old_d = (2*c+d)/d, 1/(2*d)
    # New coordinates are ((old_c-1)/(4*old_d), 1/(2*old_d)).
    target_change = s.Matrix([(c-1)/(4*d), 1/(2*d)])
    det = target_change.jacobian((c, d)).det()
    new_pure = s.cancel((det*(c*c-1)/2).subs({c: old_c, d: old_d}, simultaneous=True))
    zero([new_pure+2*c*d*(c+d)])
    print('Exact identification with the certified smooth C_conc point PASS', flush=True)


def main():
    exact_jacobi_system()
    boundary_identities()
    common_image_elimination()
    common_image_poisson_and_unique_pure()
    known_smooth_point()
    print('Concurrent pure reduction and the nonparabolic common-image membership certificate PASS')


if __name__ == '__main__':
    main()
