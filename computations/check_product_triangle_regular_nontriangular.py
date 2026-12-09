"""Full triangle system with a nontriangularizable regular boundary pencil.

2026-12-10 / v0.56. All remaining mixed and second-pure coefficients are
retained. Linear eliminations use rational constant pivots, with no generic
parameter division. The final actual conic pencil proves membership by the
already established conic-plus-line exhaustion theorem.
"""
import sympy as s

import check_product_triangle_pure_reduction as triangle

base = triangle.base
a, b, c, d = base.coords
E, field, comm, zero = base.E, triangle.field, triangle.comm, triangle.zero
N, J = E(0, 1) + E(1, 2), E(1, 0) - E(2, 1)
D = s.diag(1, 0, -1)
u, w, z, h, p, q, k = s.symbols('u w z h p q k')


def matrix(entries):
    return s.Matrix([[entries[0], entries[1], entries[2]],
                     [entries[3], entries[4], entries[5]],
                     [entries[6], entries[7], -entries[0]-entries[4]]])


def wedge(left, right):
    return s.det(s.Matrix.hstack(field(left), field(right)))


def lie(vector, polynomial):
    x, y = field(vector)
    return s.expand(x*s.diff(polynomial, c)+y*s.diff(polynomial, d)
                    -(s.diff(x, c)+s.diff(y, d))*polynomial)


def cubic_coefficients(polynomials):
    return [entry for polynomial in polynomials
            for entry in s.Poly(s.expand(polynomial), c, d).coeffs()]


def flat(matrices):
    coordinates = []
    for m in matrices:
        coordinates.extend(next(iter(s.linsolve(list(base.matrices[0]-m), base.xs[:8]))))
    replacement = dict(zip(base.xs, coordinates))
    return {ij: value.subs(replacement, simultaneous=True).applyfunc(s.expand)
            for ij, value in triangle.curvature_coefficients().items()}


def cubics(matrices, polynomial):
    return [s.expand(lie(matrices[i], polynomial)
                     +sum(coefficient*wedge(matrices[j], matrices[l])
                          for coefficient, j, l in terms))
            for i, terms in enumerate(triangle.BRACKETS)]


def constant_pivot_rank(equations, variables):
    """Check linear consistency without inverting any symbolic parameter."""
    coefficient, rhs = s.linear_eq_to_matrix(equations, variables)
    augmented = coefficient.row_join(rhs)
    rank = 0
    while rank < len(variables):
        pivot = next(((i, j)
                      for i in range(rank, augmented.rows)
                      for j in range(rank, len(variables))
                      if augmented[i, j] != 0
                      and not augmented[i, j].free_symbols), None)
        if pivot is None:
            break
        i, j = pivot
        augmented.row_swap(rank, i)
        augmented.col_swap(rank, j)
        augmented[rank, :] /= augmented[rank, rank]
        for i in range(augmented.rows):
            if i != rank and augmented[i, rank] != 0:
                augmented[i, :] = (augmented[i, :]
                                   -augmented[i, rank]*augmented[rank, :]).applyfunc(s.expand)
        rank += 1
    zero(augmented[rank:, :])
    return rank


def ordered_normalization():
    t = s.symbols('t')
    for generator, expected_n, expected_j in (
            (s.eye(3)+t*E(0, 2), N, J-t*N),
            (s.eye(3)+t*E(2, 0), N-t*J, J)):
        zero(generator*N*generator.inv()-expected_n)
        zero(generator*J*generator.inv()-expected_j)
    lam = s.symbols('lam', nonzero=True)
    generator = s.diag(lam, 1, 1/lam)
    zero(generator*N*generator.inv()-lam*N)
    zero(generator*J*generator.inv()-J/lam)
    # These generate SL2 on the ordered coefficient vectors. The residual
    # determinant is removed by the actual source scaling b' = det(C)*b.
    alpha, beta, gamma, delta = s.symbols('alpha beta gamma delta')
    C = s.Matrix([[alpha, gamma], [beta, delta]])
    transform = s.diag(1, C.det())*C.inv()
    zero((transform*C-s.diag(1, C.det())).applyfunc(s.cancel))
    assert s.cancel(transform.det()) == 1
    print('Ordered nontriangular pencil: target SL2 and actual source scaling PASS')


def full_elimination():
    variables = s.symbols('m0:24')
    HH, QQ, LL = [matrix(variables[i:i+8]) for i in (0, 8, 16)]
    boundary = list(comm(QQ, N))+list(comm(HH, N)+comm(QQ, J)-N)
    boundary += list(comm(HH, J)+comm(LL, N)-J)+list(comm(LL, J))
    assert constant_pivot_rank(boundary, variables) == 21
    H = u*J+w*N+(z-1)*D
    Q = u*N+(z-2)*N*N
    L = w*J+z*J*J
    zero(list(comm(Q, N))+list(comm(H, N)+comm(Q, J)-N)
         +list(comm(H, J)+comm(L, N)-J)+list(comm(L, J)))

    av, bv = s.symbols('a0:8'), s.symbols('b0:10')
    A0, BB = matrix(av), sum(x*y for x, y in zip(bv, base.monomials))
    two_cubics = cubic_coefficients([
        lie(N, BB)-wedge(A0, N)+wedge(Q, J),
        lie(J, BB)-wedge(A0, J)+wedge(H, J)+wedge(N, L)])
    assert constant_pivot_rank(two_cubics, av+bv) == 15
    A = s.Matrix([[h+z-1, -q+2*w, 0],
                  [-3*p-u, -2*h-z+1, -3*q+2*w],
                  [0, p+u, h]])
    B = c*(d+p*c+q*c*d+h*c*c)
    zero([lie(N, B)-wedge(A, N)+wedge(Q, J),
          lie(J, B)-wedge(A, J)+wedge(H, J)+wedge(N, L)])

    sv, kv = s.symbols('s0:8'), s.symbols('k0:8')
    SS, KK = matrix(sv), matrix(kv)
    linear_flat = list(comm(Q, A)+comm(SS, N)-Q)
    linear_flat += list(comm(H, A)+comm(Q, L)+comm(SS, J)+comm(KK, N))
    linear_flat += list(comm(H, L)+comm(KK, J)+comm(L, A)+L)
    assert constant_pivot_rank(linear_flat, sv+kv+(p, q)) == 17
    S = s.Matrix([[h*u+2*u, -k+2*u*w, w*z+2*w],
                  [-u*u, -2*h*u-u*z+u, -k+2*u*w-z*z+2*z],
                  [0, u*u, h*u+u*z-3*u]])
    K = s.Matrix([[h*w+w*z+w, w*w, 0],
                  [-k-z*z+2*z, -2*h*w-w*z+w, w*w],
                  [u*z-4*u, k, h*w-2*w]])
    A, B = A.subs({p: 0, q: 0}), B.subs({p: 0, q: 0})
    zero(list(comm(Q, A)+comm(S, N)-Q)
         +list(comm(H, A)+comm(Q, L)+comm(S, J)+comm(K, N))
         +list(comm(H, L)+comm(K, J)+comm(L, A)+L))
    matrices = [A, H, N, Q, J, S, K, L]
    T = cubics(matrices, B)
    zero([T[7]+2*(c*c*w+2*d*w+2*u)])
    print('Complete boundary / cubic / flat eliminations: constant ranks 21/15/17 PASS')

    matrices = [m.subs({u: 0, w: 0}) for m in matrices]
    residual = [entry for value in flat(matrices).values() for entry in value]
    residual += cubic_coefficients(cubics(matrices, B))
    f, g, v = k+h*(2*h+z-1), k*(h+z-1), k*(k+z*(z-2))
    zero([k*f-v+(z-1-2*h)*g-k])
    actual = s.groebner(residual, k, h, z, domain=s.QQ)
    expected = s.groebner([k, h*(2*h+z-1), h*z*(z-2)], k, h, z, domain=s.QQ)
    assert actual == expected
    print('Full residual ideal equals (k, h(2h+z-1), hz(z-2)): PASS')


def normal_form(parameter=z, pure_parameter=h):
    """Eight ordered matrices; valid iff h(2h+z-1)=hz(z-2)=0."""
    z, h = parameter, pure_parameter
    return [s.diag(h+z-1, -2*h-z+1, h), (z-1)*D,
            N, (z-2)*E(0, 2), J, z*(2-z)*E(1, 2),
            z*(2-z)*E(1, 0), -z*E(2, 0)], c*d+h*c**3


def triangle_family(parameter=z):
    matrices, B = normal_form(parameter, 0)
    U = sum((source[0]*m for source, m in zip(base.source, matrices)), s.zeros(3))
    V = sum((source[1]*m for source, m in zip(base.source, matrices)), s.zeros(3))
    pi = base.bivector(U, V, B)
    pi[0, 1], pi[1, 0] = a*b, -a*b
    return pi


def conic_membership():
    epsilon = s.symbols('epsilon')
    pi = triangle_family()
    delta = base.bivector(-E(2, 0), z*E(1, 0)+E(2, 1)+a*z*E(2, 0), z)
    delta[0, 1], delta[1, 0] = 1, -1
    zero([delta[i, j]-value for (i, j), value in
          zip(((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)),
              (1, 0, -1, z, a*z+c, z))])
    zero(base.jacobi(pi+epsilon*delta))
    # The normalized first pure equation is x0(x1*x2+epsilon*x0**2).
    x0, x1, x2 = s.symbols('x0 x1 x2')
    conic = x1*x2+epsilon*x0*x0
    assert s.hessian(conic, (x0, x1, x2)).det() == -2*epsilon
    assert s.expand(conic.subs(x0, 0)) == x1*x2
    for hz in ((s.Rational(1, 2), 0), (-s.Rational(1, 2), 2)):
        matrices, B = normal_form(hz[1], hz[0])
        zero([entry for value in flat(matrices).values() for entry in value])
        zero(cubics(matrices, B))
    print('Universal actual conic-plus-secant Poisson pencil and two isolated cases: PASS')


def main():
    ordered_normalization()
    full_elimination()
    conic_membership()
    print('Entire nontriangularizable regular-boundary branch: exact checks PASS')


if __name__ == '__main__':
    main()
