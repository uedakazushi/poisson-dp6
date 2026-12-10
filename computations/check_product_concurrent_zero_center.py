"""Concurrent zero-center / zero-second-pure structure and independent branch.

2026-12-10 / v0.67. Python 3 + SymPy; exact rational arithmetic.
The zero-center B=0 wedge equations, boundary reductions, independent
normal form, and the all-parameter B^triangle degeneration are checked.
The support lemma and the UFD argument remain geometric proofs in the text.
Dependent membership is checked separately by the simple/resonant membership
checkers. This structural checker makes no claim for B != 0.
"""
import sympy as s
import check_product_concurrent_pure_reduction as full
import check_product_doubleline_regular as regular

base = full.base
a, b, c, d = base.coords
E = base.E
zero = full.zero


def matrix(values):
    out = s.zeros(4)
    for ij, value in zip(regular.engine.PAIRS, values):
        out[ij], out[ij[::-1]] = value, -value
    return out


def push(pi, forward, inverse):
    derivative = s.Matrix(forward).jacobian(base.coords)
    return (derivative*pi*derivative.T).subs(
        inverse, simultaneous=True).applyfunc(s.cancel)


def flat(matrices):
    return [s.expand(value) for entry in full.curvature_coefficients(matrices).values()
            for value in entry if value]


def globality(pi):
    point = regular.dictionary(pi.applyfunc(s.expand))
    regular.engine.coordinates(point)


def zero_pure_wedges():
    C, D, P, Q, _, S, K, _ = base.matrices
    matrices = [C, D, P, Q, s.zeros(3), S, K, s.zeros(3)]
    wedge = lambda X, Y: s.det(s.Matrix.hstack(full.field(X), full.field(Y)))
    expected = [2*wedge(P, K), wedge(P, K), -wedge(C, P),
                -wedge(D, Q)+wedge(P, S), 0,
                wedge(C-D, S)+wedge(Q, K), wedge(C, K), 0]
    zero([x-y for x, y in zip(full.cubic_equations(matrices, 0), expected)])
    print('Full B=R=L=0 cubic specialization, without rank restriction: PASS', flush=True)


def regular_boundary_exclusion():
    N = E(0, 1)+E(1, 2)
    H = s.diag(-1, 0, 1)
    gamma, q, r, u, v, dd, ee = s.symbols('gamma q r u v dd ee')
    Q = H+q*N+r*N*N
    matrices = [gamma*N, -gamma*N, N, Q, s.zeros(3),
                -2*H+u*N+v*N*N, s.zeros(3), s.zeros(3)]
    zero(flat(matrices))
    cubics = full.cubic_equations(matrices, 0)
    f = s.Poly(cubics[3], c, d).coeff_monomial(c*c*d)
    g = s.Poly(cubics[5], c, d).coeff_monomial(c*c*d)
    zero([f-(2-gamma), g-4*gamma, 4*f+g-8])
    matrices = [-N, dd*N+ee*N*N, N, Q, s.zeros(3),
                -(dd+1)*H+ee*E(0, 1)+u*N+v*N*N,
                s.zeros(3), s.zeros(3)]
    zero(flat(matrices))
    cubics = full.cubic_equations(matrices, 0)
    f = s.Poly(cubics[3], c, d).coeff_monomial(c*c*d)
    g = s.Poly(cubics[5], c, d).coeff_monomial(c*c*d)
    zero([f-(2*dd+1), g+(dd+1)**2,
          -4*g-(f+2)*f-1])
    print('Regular boundary: exact scalar contradictions 8 and 1: PASS', flush=True)


def row_reduction_identities():
    # Matrices preserving e0 have a 2x2 quotient F = Q_22-Q_00 I.
    pv, cv, kv, dv = [s.Matrix(1, 2, s.symbols(name+'0:2'))
                      for name in ['p', 'c', 'k', 'd']]
    F, G = [s.Matrix(2, 2, s.symbols(name+'0:4')) for name in ['f', 'g']]
    qq, ss = [s.Matrix(1, 2, s.symbols(name+'0:2')) for name in ['q', 's']]

    def radical(row):
        return s.Matrix([[0, row[0], row[1]], [0, 0, 0], [0, 0, 0]])

    def parabolic(T, row):
        diagonal = -s.trace(T)/3
        return s.Matrix([[diagonal, row[0], row[1]],
                         [0, T[0, 0]+diagonal, T[0, 1]],
                         [0, T[1, 0], T[1, 1]+diagonal]])

    P, C, K, D = [radical(row) for row in [pv, cv, kv, dv]]
    Q, S = parabolic(F, qq), parabolic(G, ss)
    matrices = [C, D, P, Q, s.zeros(3), S, K, s.zeros(3)]
    cc = full.curvature_coefficients(matrices)
    expected = [-pv*F+pv, -cv*F-pv*G-dv-2*pv,
                -kv*F-cv*G-cv+dv-2*kv, -kv*G+kv]
    for i, row in enumerate(expected):
        zero(cc[i, 0]-radical(row))
    zero(q for (i, j), M in cc.items() if j for q in M)
    x = s.Matrix([c, d])
    delta_F, delta_G = s.det(s.Matrix.hstack(x, F*x)), s.det(s.Matrix.hstack(x, G*x))
    cubics = full.cubic_equations(matrices, 0)
    zero([cubics[3]-(dv*x)[0]*delta_F+(pv*x)[0]*delta_G,
          cubics[5]+((cv-dv)*x)[0]*delta_G-(kv*x)[0]*delta_F])
    # The second UFD branch, d0 independent of p, gives the constant 2.
    h, u, v, w = s.symbols('h u v w')
    p0, d0, c0 = s.Matrix([[1, 0]]), s.Matrix([[0, 1]]), s.Matrix([[h, 1]])
    f0 = s.Matrix([[1, 0], [u, v]])
    g0 = s.Matrix([[w, 1-v], [0, w+u]])
    assert (c0*f0+p0*g0+d0+2*p0)[1] == 2
    # In the first branch, h != 0, c0 independent of p: lambda=1,h=-1.
    lam = s.symbols('lam')
    p0, c0 = s.Matrix([[1, 0]]), s.Matrix([[0, 1]])
    f0 = s.Matrix([[1, 0], [-2*h-lam-2, 0]])
    k0, g0 = h*(c0-h*p0), h*f0+lam*s.eye(2)
    value = (k0*g0-k0)/h
    zero([value[1]-(lam-1), value[0].subs(lam, 1)+3*h*(h+1)])
    print('Full 2x2 quotient equations and both UFD branch identities: PASS', flush=True)


def independent_full_kernel():
    matrices = [E(0, 2), base.matrices[1], E(0, 1), base.matrices[3],
                s.zeros(3), base.matrices[5], s.zeros(3), s.zeros(3)]
    equations = flat(matrices)
    variables = sorted(set().union(*(q.free_symbols for q in equations)), key=str)
    solution = next(iter(s.linsolve(equations, variables)))
    rule = dict(zip(variables, solution))
    reduced = [M.subs(rule, simultaneous=True) for M in matrices]
    zero(flat(reduced))
    equations = list(dict.fromkeys(q for value in full.cubic_equations(reduced, 0)
                                  for q in s.Poly(value, c, d).coeffs() if q))
    variables = sorted(set().union(*(q.free_symbols for q in equations)), key=str)
    expected = [base.xs[40]-base.xs[41],
                (base.xs[41]+1)*(base.xs[41]+2), base.xs[44], base.xs[45]]
    assert list(s.groebner(equations, *variables)) == list(s.groebner(expected, *variables))
    assert set(variables) == {base.xs[i] for i in [40, 41, 44, 45]}
    for lam in [-1, -2]:
        final = [M.subs({base.xs[40]: lam, base.xs[41]: lam,
                        base.xs[44]: 0, base.xs[45]: 0}) for M in reduced]
        zero(flat(final))
        zero(full.cubic_equations(final, 0))
        U = final[2]+a*final[0]
        V = final[3]+a*final[5]+b*final[1]
        pi = base.bivector(U, V, 0)
        pi[0, 1], pi[1, 0] = a*(a-1), -a*(a-1)
        zero(base.jacobi(pi))
        if lam == -2:
            assert s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]
                            +pi[0, 3]*pi[1, 2]) == 0
    print('All 24 remaining matrix coefficients: exact linear kernel, two-branch ideal: PASS', flush=True)


def independent_family(q0, q1, s0, s1):
    return matrix([a*(a-1), 1+a*d, 0,
                   (a-1)*c+q0+a*s0+(q1+a*s1)*d, -1-d, 0])


def dependent_remainder():
    """Exact inputs used by the separate dependent-membership checkers."""
    q0, q1, hh, kk = s.symbols('q0 q1 hh kk')
    sigma = matrix([a*(a-1), 1, 0, (2*a-1)*c+q0+q1*d, hh+kk*d, 0])
    globality(sigma)
    zero(base.jacobi(sigma))
    P = E(0, 1)
    raw = [-P, base.matrices[1], P, base.matrices[3], s.zeros(3),
           base.matrices[5], s.zeros(3), s.zeros(3)]
    equations = flat(raw)
    variables = sorted(set().union(*(q.free_symbols for q in equations)), key=str)
    rule = dict(zip(variables, next(iter(s.linsolve(equations, variables)))))
    raw = [M.subs(rule, simultaneous=True) for M in raw]
    cubics = full.cubic_equations(raw, 0)
    assert s.Poly(cubics[5], c, d).coeff_monomial(d**3) == base.xs[44]**2
    # The squared equation permits m44=0 on closed points; it is not an ideal equality.
    ell, h, q, r, theta, k, v, w = s.symbols('ell h q r theta k v w')
    u = q*k-h*(theta+1)
    phi = -ell*(theta+1)+r*k+2*theta+1
    rename = {base.xs[25]: ell, base.xs[29]: h, base.xs[30]: q,
              base.xs[31]: r, base.xs[40]: theta, base.xs[41]: phi,
              base.xs[43]: k, base.xs[44]: 0, base.xs[45]: u,
              base.xs[46]: v, base.xs[47]: w}
    Q = s.Matrix([[-(ell+1)/3, -q, -r], [0, (2-ell)/3, 0],
                  [0, h, (2*ell-1)/3]])
    S = s.Matrix([[-(theta+phi)/3, -v, -w], [0, (2*theta-phi)/3, 0],
                  [k, u, (-theta+2*phi)/3]])
    D = -(theta+1)*P+k*E(2, 1)
    matrices = [-P, D, P, Q, s.zeros(3), S, s.zeros(3), s.zeros(3)]
    for obtained, wanted in zip(raw, matrices):
        zero(obtained.subs(rename, simultaneous=True)-wanted)
    zero(flat(matrices))
    cubics = full.cubic_equations(matrices, 0)
    f = k*(v-theta*q)+theta*h*(theta+1)
    g = k*(w-theta*r)+theta*(ell-1)*(theta+1)
    zero([value-(c**3*f+c*c*d*g if i == 5 else 0)
          for i, value in enumerate(cubics)])
    print('Dependent remaining inputs: universal sigma family and exact two-equation tau form: PASS', flush=True)


def universal_family_and_degeneration():
    q0, q1, s0, s1 = s.symbols('q0 q1 s0 s1')
    pi = independent_family(q0, q1, s0, s1)
    zero(base.jacobi(pi))
    globality(pi)
    normalized = push(pi, [a, b, c+s0+(q0+s0)*d, d],
                      {c: c-s0-(q0+s0)*d})
    zero(normalized-independent_family(0, q1, 0, s1-q0-s0))
    eps = s.symbols('eps', nonzero=True)
    S, T = s.symbols('S T')
    tt, ss, rr = eps*T, 1+eps*S, 1/eps
    phi = matrix([a*b, a*c, tt*a*d+rr*c-ss*rr*b,
                  ss*b*c-c*c, b*d-c*d, (1-ss)*c*d])
    family = push(eps*phi,
                  [a/(a-b), (1-a+b)/(eps*(a-b)), c, d+1/eps],
                  {a: a/(1+eps*b), b: (a-1)/(1+eps*b), d: d-1/eps})
    for value in family:
        assert s.denom(value).free_symbols.isdisjoint({eps})
    family = family.applyfunc(s.expand)
    globality(family)
    zero(base.jacobi(family))
    limit = family.subs(eps, 0)
    expected = matrix([a*(a-1), 0, c+1-a, -c*(c+1),
                       S*(a-1)+T*a+(a-c-1)*d, 0])
    zero(limit-expected)
    normalized = push(limit, [a, b, d/(c+1), -1/(c+1)],
                      {c: -1/d-1, d: -c/d})
    zero(normalized-independent_family(0, S, 0, -S-T))
    print('Universal four-parameter Jacobi, globality and legal normalization: PASS', flush=True)
    print('All-coefficient B^triangle degeneration, polynomial extension and exact limit: PASS', flush=True)


def main():
    zero_pure_wedges()
    regular_boundary_exclusion()
    row_reduction_identities()
    independent_full_kernel()
    universal_family_and_degeneration()
    dependent_remainder()
    print('Concurrent zero-center B=0 structure and independent-boundary membership: PASS')


if __name__ == '__main__':
    main()
