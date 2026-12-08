"""Two nonzero triangle cross coefficients are commuting minimal nilpotents.

2026-12-09 / v0.54. Exact symbolic certificates for a closed-point theorem.
All ten coefficients of the second pure cubic are retained. The argument uses
only the homogeneous equations, so P and Q are unrestricted. It does not claim
that the corresponding coefficient scheme is reduced.
"""
import sympy as s

import check_product_triangle_one_boundary as ob
import check_product_triangle_minimal as minimal

c, d, E = ob.c, ob.d, ob.E
third = s.Rational(1, 3)


def comm(A, B):
    return A*B-B*A


def zero(values):
    assert all(s.expand(v) == 0 for v in values)


def cubic_residuals(A, H, R, S, B):
    return [ob.lie(A, B)-ob.wedge(R, S),
            ob.lie(H, B)+ob.wedge(R, S),
            ob.lie(R, B)-ob.wedge(A-H, R),
            ob.lie(S, B)+ob.wedge(A-H, S)]


def general_matrix(prefix):
    variables = s.symbols(prefix+'0:8')
    matrix = sum((x*M for x, M in zip(variables, ob.base.target)), s.zeros(3))
    return variables, matrix


def regular_normalization():
    N = E(0, 1)+E(1, 2)
    H = s.diag(1, 0, -1)
    u, v = s.symbols('u v')
    z, general = general_matrix('z')
    linear = s.linear_eq_to_matrix(list(comm(general, N)-N), z)[0]
    assert len(linear.nullspace()) == 2
    zero(comm(H+u*N+v*N*N, N)-N)
    Z = u*N+v*N*N/2
    T, Ti = s.eye(3)+Z+Z*Z/2, s.eye(3)-Z+Z*Z/2
    zero(T*Ti-s.eye(3))
    zero(T*N*Ti-N)
    zero(T*(H+u*N+v*N*N)*Ti-H)
    print('Every regular grading normalizes by the centralizer of N: PASS')


def regular_cross_vanishes():
    alpha, beta, u, w, p, q, t, k = s.symbols('alpha beta u w p q t k')
    parameters = (alpha, beta, u, w, p, q, t, k)
    N = E(0, 1)+E(1, 2)
    H = s.diag(1, 0, -1)
    A = s.Matrix([[alpha, u, (q-p)/2], [-k, beta, w],
                  [0, k, -alpha-beta]])
    S = s.Matrix([[-(2*u+w)/3, p, t], [0, (u-w)/3, q],
                  [k, 0, (u+2*w)/3]])
    zero(comm(H, A)+comm(S, N))
    # This is the whole affine linear solution space, not a restricted ansatz.
    az, generalA = general_matrix('az')
    sz, generalS = general_matrix('sz')
    linear = s.linear_eq_to_matrix(list(comm(H, generalA)+comm(generalS, N)), (*az, *sz))[0]
    assert len(linear.nullspace()) == len(parameters)
    assert s.Matrix(list(A)+list(S)).jacobian(parameters).rank() == len(parameters)

    B = ((1-alpha-beta)*c**3-w*c*c*d+k*c*c+(q-p)*c*d*d/2
         +(2*alpha+beta-2)*c*d-t*d**3/3+(u+w)*d*d-k*d)
    actual = cubic_residuals(A, H, N, S, minimal.Bfull)
    linearB = ob.coefficients(actual[1:3])
    solved = next(iter(s.linsolve(linearB, minimal.q)))
    rule = dict(zip(minimal.q, solved))
    zero([minimal.Bfull.subs(rule)-B])
    assert not (set(minimal.q) & set().union(*(v.free_symbols for v in solved)))
    residual = cubic_residuals(A, H, N, S, B)
    zero(residual[1:3])

    # First closed-point step: -3 k^2=0 implies k=0 over C.
    assert s.Poly(residual[0], c, d).coeff_monomial(c) == -3*k*k
    matrix = comm(S, A)-S
    diagonal = [matrix[i, i].subs(k, 0) for i in range(3)]
    assert next(iter(s.linsolve(diagonal, (u, w)))) == (0, 0)
    coefficient = s.Poly(residual[0].subs({k: 0, u: 0, w: 0}), c, d).coeff_monomial(c*d*d)
    assert s.expand(coefficient-2*(p-q)) == 0
    reduced = {k: 0, u: 0, w: 0, q: p}
    zero(A.subs(reduced)-s.diag(alpha, beta, -alpha-beta))
    zero(S.subs(reduced)-p*N-t*N*N)

    # p != 0 forces A=-H and t=0, contradicting the R and S pure equations.
    matrix = matrix.subs(reduced)
    zero([matrix[0, 1]-p*(beta-alpha-1),
          matrix[1, 2]-p*(-alpha-2*beta-1),
          matrix[0, 2]-t*(-2*alpha-beta-1)])
    assert next(iter(s.linsolve([beta-alpha-1, -alpha-2*beta-1],
                              (alpha, beta)))) == (-1, 0)
    assert matrix[0, 2].subs({alpha: -1, beta: 0}) == t
    specialized = [s.expand(f.subs(reduced).subs({alpha: -1, beta: 0, t: 0}))
                   for f in residual]
    zero([specialized[3]-p*specialized[2]+4*p*ob.wedge(H, N)])
    assert s.expand(ob.wedge(H, N)-d*(2*d-c*c)) == 0

    # p=0,t !=0 forces alpha=0,beta=-1 and leaves the nonzero c^3 coefficient.
    specialized = s.expand(residual[0].subs(reduced).subs(p, 0))
    zero([s.Poly(specialized, c, d).coeff_monomial(d**3)-t*(alpha+beta+1)])
    assert next(iter(s.linsolve([2*alpha+beta+1, alpha+beta+1],
                              (alpha, beta)))) == (0, -1)
    assert s.Poly(specialized.subs({alpha: 0, beta: -1}), c, d).coeff_monomial(c**3) == -6
    print('Full regular R subsystem: all ten B coefficients; closed-point S=0: PASS')


def trace_certificate():
    # Universal identity: tr(( [H,A]+[S,R] )A) = -tr(R[S,A]).
    _, A = general_matrix('ta')
    _, H = general_matrix('th')
    _, R = general_matrix('tr')
    _, S = general_matrix('ts')
    zero([s.trace((comm(H, A)+comm(S, R))*A)+s.trace(R*comm(S, A))])
    print('Flatness and [S,A]=S imply tr(RS)=0: PASS')


def chain_is_impossible():
    x, z, p, q, r, u, v, w, ell = s.symbols('x z p q r u v w ell')
    R, S = E(0, 1), E(1, 2)
    A = s.Matrix([[third-2*x/3, 0, q], [p, x/3-2*third, r],
                  [0, 0, x/3+third]])
    H = s.Matrix([[third-z/3, u, v], [0, -z/3-2*third, 0],
                  [0, w, 2*z/3+third]])
    zero(comm(S, A)-S)
    zero(comm(H, R)-R)
    az, generalA = general_matrix('ca')
    hz, generalH = general_matrix('ch')
    for fixed, variables, condition in [
            (A, az, comm(S, generalA)-S),
            (H, hz, comm(generalH, R)-R)]:
        linear = s.linear_eq_to_matrix(list(condition), variables)[0]
        assert len(linear.nullspace()) == 4
        assert len(fixed.free_symbols) == 4

    residual = cubic_residuals(A, H, R, S, minimal.Bfull)
    variables = (*minimal.q, x, w)
    solution = next(iter(s.linsolve(ob.coefficients(residual[2:]), variables)))
    rule = dict(zip(variables, solution))
    assert rule[x] == rule[w] == 0
    B = u*c*c*d/2+(v-q)*c*d*d-z*c*d+minimal.q[6]*d**3-r*d*d-p*d/2
    zero([minimal.Bfull.subs(rule)-B])
    assert set(minimal.q) & B.free_symbols == {minimal.q[6]}
    A, H = A.subs({x: 0, w: 0}), H.subs({x: 0, w: 0})
    cubic = cubic_residuals(A, H, R, S, B)
    zero(cubic[2:])
    curvature = comm(H, A)+comm(S, R)
    hcoeff = s.Poly(cubic[1], c, d).coeff_monomial(c*d*d)
    assert s.expand(curvature[0, 1]+u) == 0
    assert s.expand(curvature[0, 2]+q*z-r*u+1) == 0
    assert s.expand(hcoeff-(1-q*z-r*u)) == 0
    # Explicit unit-ideal certificate after the exact linear elimination.
    assert s.expand(hcoeff-curvature[0, 2]-2*r*curvature[0, 1]) == 2
    print('Ordered minimal noncommuting chain: explicit constant 2 certificate: PASS')


def main():
    regular_normalization()
    regular_cross_vanishes()
    trace_certificate()
    chain_is_impossible()


if __name__ == '__main__':
    main()
