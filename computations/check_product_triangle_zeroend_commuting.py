"""Independent commuting endpoint matrices with two zero triangle endpoints.

2026-12-10 / v0.58. All eight A0 and H coefficients and all ten second-pure
coefficients enter the constant-coefficient linear reductions. The image
case forces Q=S=0; the kernel case forces a conic/line or double-line pure.
Closed-point nilpotence and geometric membership are proved in the text.
"""
import sympy as s
import check_product_triangle_regular_nontriangular as shared

E, comm, zero = shared.E, shared.comm, shared.zero
c, d = shared.c, shared.d
F = E(0, 2)


def coefficient(polynomial, i, j):
    return s.Poly(s.expand(polynomial), c, d).coeff_monomial(c**i*d**j)


def normalizations_and_centralizers():
    k, n = s.symbols('k n', nonzero=True)
    m, t, q, u, v = s.symbols('m t q u v')
    for K, g, expected in (
            (k*E(0, 1)+m*F,
             s.diag(1, k, 1)*(s.eye(3)+(m/k)*E(1, 2)), E(0, 1)),
            (m*F+n*E(1, 2),
             s.diag(1, 1/n, 1)*(s.eye(3)-(m/n)*E(0, 1)), E(1, 2))):
        zero((g*F*g.inv()-F).applyfunc(s.cancel))
        zero((g*K*g.inv()-expected).applyfunc(s.cancel))
    image = s.Matrix([[t, q, u], [0, t, 0], [0, v, -2*t]])
    endpoint = s.Matrix([[t, q, u], [0, -2*t, v], [0, 0, t]])
    variables = s.symbols('z0:8')
    X = shared.matrix(variables)
    for N, C in ((F, endpoint), (E(0, 1), image)):
        equations = list(comm(X, N))
        mat, _ = s.linear_eq_to_matrix(equations, variables)
        assert mat.rank() == 4
        zero(comm(C, N))
        zero([s.trace(C**3)+6*t**3])
    zero(endpoint.subs(t, 0)**2-q*v*F)
    print('Actual target centralizer normalizations and full nilpotent centralizers: PASS')


def full_linear_reduction(K, expected_rank):
    av, hv, bv = s.symbols('a0:8'), s.symbols('h0:8'), s.symbols('b0:10')
    A, H = shared.matrix(av), shared.matrix(hv)
    B = sum(x*y for x, y in zip(bv, shared.base.monomials))
    equations = list(comm(H, F)-F)+list(comm(H-A, K)+K)
    equations += shared.cubic_coefficients([
        shared.lie(F, B)-shared.wedge(A, F),
        shared.lie(K, B)+shared.wedge(A, K)])
    variables = av+hv+bv
    assert shared.constant_pivot_rank(equations, variables) == expected_rank
    solution = next(iter(s.linsolve(equations, variables)))
    rule = dict(zip(variables, solution))
    assert len(set().union(*(entry.free_symbols for entry in solution))) == 26-expected_rank
    return A.subs(rule), H.subs(rule), s.expand(B.subs(rule)), av, hv, bv


def image_case():
    A, H, B, av, hv, bv = full_linear_reduction(E(0, 1), 17)
    t, x, z, y, w = hv[4], av[1], av[2], hv[1], hv[2]
    zero(A-s.Matrix([[1-t, x, z], [0, (t-1)/2, 0], [0, 0, (t-1)/2]]))
    zero(H-s.Matrix([[(1-t)/2, y, w], [0, t, 0], [0, 0, -(t+1)/2]]))
    zero([B-bv[3]*d**3-bv[6]*c*d*d-bv[8]*c*c*d-bv[9]*c**3])
    T0, T1 = shared.lie(A, B), shared.lie(H, B)
    # Constant linear certificates, including all resonant values of t.
    zero([coefficient(T1+T0, 0, 3)+3*bv[3],
          coefficient(T1, 1, 2)+bv[6],
          coefficient(T1-T0, 2, 1)-bv[8],
          coefficient(T1-2*T0, 3, 0)-3*bv[9]])
    q, u, v, r, zeta, j = s.symbols('q u v r zeta j')
    Q = q*E(0, 1)+u*F+v*E(1, 2)
    S = r*E(0, 1)+zeta*F+j*E(2, 1)
    ms = [A, H, F, Q, s.zeros(3), S, E(0, 1), s.zeros(3)]
    ff, tt = shared.flat(ms), shared.cubics(ms, s.S.Zero)
    zero([ff[1, 0][1, 2]+v, ff[2, 0][2, 1]+j])
    rule = {v: 0, j: 0}
    zero([coefficient(tt[3], 2, 1).subs(rule)-ff[1, 0][0, 1].subs(rule)-3*q,
          coefficient(tt[3], 1, 2).subs(rule)-ff[1, 0][0, 2].subs(rule)-3*u,
          coefficient(tt[5], 2, 1).subs(rule)-ff[2, 0][0, 1].subs(rule)-3*r,
          coefficient(tt[5], 1, 2).subs(rule)-ff[2, 0][0, 2].subs(rule)-3*zeta])
    print('Common-image endpoints: full rank-17 reduction, all B=0, and Q=S=0: PASS')


def kernel_case():
    A, H, B, av, hv, bv = full_linear_reduction(E(1, 2), 18)
    mu, beta, delta, alpha, gamma, nu = bv[1], bv[2], bv[3], bv[5], bv[6], bv[8]
    zero(A-s.Matrix([[-alpha/3, -2*nu, -gamma],
                     [-2*mu, -alpha/3, -beta], [0, 0, 2*alpha/3]]))
    zero(H-s.Matrix([[alpha/3+1, -2*nu, hv[2]],
                     [0, -2*alpha/3-1, hv[5]], [0, 0, alpha/3]]))
    zero([B-d*(mu+beta*d+delta*d*d+alpha*c+gamma*c*d+nu*c*c)])
    curvature = comm(H, A)
    T0 = shared.lie(A, B)+2*shared.wedge(F, E(1, 2))
    zero([curvature[1, 0]+coefficient(T0, 0, 1)-4*mu,
          curvature[0, 1]-coefficient(T0, 2, 1)+4*nu,
          coefficient(T0, 0, 3)-2*(alpha*delta-beta*gamma+1)])
    x0, x1, x2 = s.symbols('x0 x1 x2')
    conic = alpha*x0*x1+beta*x0*x2+gamma*x1*x2+delta*x2*x2
    zero([s.hessian(conic, (x0, x1, x2)).det()
          -2*alpha*(beta*gamma-alpha*delta)])
    zero([conic.subs(x2, 0)-alpha*x0*x1,
          conic.subs(alpha, 0)-x2*(beta*x0+gamma*x1+delta*x2)])
    print('Common-kernel endpoints: full rank-18 reduction, conic/secant or double-line pure: PASS')


def main():
    normalizations_and_centralizers()
    image_case()
    kernel_case()
    print('Independent commuting P,K with R=L=0: all closed points assigned; PASS')


if __name__ == '__main__':
    main()
