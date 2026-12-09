"""Three independent common-kernel triangle boundary pencils lie in K_s.

2026-12-10 / v0.57. All six ordered boundary coefficients are nonzero.
The full matrix and ten-coefficient cubic equations are retained.  Divisions
are only by the explicitly nonzero boundary coefficients.  The final
identification uses actual target PGL3 transformations, not a transpose.
"""

import sympy as s

import check_product as sparse
import check_product_casimir_components as casimir
import check_product_triangle_regular_triangular as shared

base = shared.base
a, b, c, d = base.coords
E, zero = shared.E, shared.zero
p, r, q, sigma, k, ell = s.symbols('p r q sigma k ell', nonzero=True)


def boundary_matrices():
    return (p*E(2, 0), r*E(1, 0), q*E(2, 1), sigma*E(0, 1),
            k*E(0, 2), ell*E(1, 2))


def elimination():
    """Record every off-diagonal elimination and the residual scalar system."""
    A, _ = shared.general_matrix('a')
    H, _ = shared.general_matrix('h')
    P, R, Q, S, K, L = boundary_matrices()
    ff = shared.flat([A, H, P, Q, R, S, K, L])
    zero([
        ff[1, 0][0, 1]+q*A[0, 2],
        ff[1, 0][1, 1]+q*A[1, 2],
        ff[1, 0][2, 0]-q*A[1, 0],
        ff[2, 0][2, 1]+sigma*A[2, 0],
        ff[0, 1][0, 0]-p*H[0, 2],
        ff[0, 1][1, 0]-p*H[1, 2],
        ff[0, 1][2, 1]+p*H[0, 1],
        ff[0, 2][2, 0]-r*H[2, 1],
        ff[2, 1][0, 0]-k*(A[2, 0]-H[2, 0]),
        ff[2, 1][1, 2]-k*(H[1, 0]-A[1, 0]),
        ff[2, 1][0, 1]-k*(A[2, 1]-H[2, 1]),
        ff[1, 2][0, 2]-ell*(H[0, 1]-A[0, 1]),
    ])
    # The twelve preceding equations successively kill the twelve off-diagonal
    # entries. All their divisors belong to the six declared nonzero inputs.
    A = s.diag(A[0, 0], A[1, 1], A[2, 2])
    H = s.diag(H[0, 0], H[1, 1], H[2, 2])
    ff = shared.flat([A, H, P, Q, R, S, K, L])
    zero(ff[1, 1]-s.diag(k*p+r*sigma, -ell*q-r*sigma, ell*q-k*p))
    zero([
        ff[1, 0][2, 1]-q*(A[0, 0]+2*A[1, 1]-1-p*sigma/q),
        ff[2, 0][0, 1]-sigma*(-A[0, 0]+A[1, 1]-1-k*q/sigma),
        ff[0, 1][2, 0]-p*(-2*H[0, 0]-H[1, 1]-1+q*r/p),
        ff[0, 2][1, 0]-r*(-H[0, 0]+H[1, 1]-1+ell*p/r),
    ])
    print('Full flatness: all off-diagonals vanish and kp=ell*q=-r*sigma: PASS')


def full_family():
    u, v = q*r/p, p*sigma/q
    kval, lval = -r*sigma/p, -r*sigma/q
    A = s.diag((2*u+v-1)/3, (-u+v+2)/3, (-u-2*v-1)/3)
    H = s.diag((u-v-2)/3, (u+2*v+1)/3, (-2*u-v+1)/3)
    P, R, Q, S, K, L = boundary_matrices()
    matrices = [A, H, P, Q, R, S, K.subs(k, kval), L.subs(ell, lval)]
    zero([entry for mat in shared.flat(matrices).values() for entry in mat])
    tt = shared.cubics(matrices, base.B)
    zero([tt[2]-p*(s.diff(base.B, d)-c),
          tt[4]-r*(s.diff(base.B, c)-d)])
    constant = s.symbols('constant')
    tt_constant = shared.cubics(matrices, c*d+constant)
    zero([tt_constant[5]-3*sigma*constant*c])
    zero(shared.cubics(matrices, c*d))
    U = a*A+P+b*R+a*a*matrices[6]+a*b*matrices[7]
    V = b*H+Q+a*S+a*b*matrices[6]+b*b*matrices[7]
    pi = base.bivector(U, V, c*d)
    pi[0, 1], pi[1, 0] = a*b, -a*b
    zero(base.jacobi(pi))
    expected_pf = ((-a*c*q+b*p)*(-a*d*sigma+q)*(-b*d*r+c*p)
                   *(p*p*sigma+p*q-q*q*r)/(p*p*q*q))
    zero([pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]
          +pi[0, 3]*pi[1, 2]-expected_pf])
    print('All ten second-pure coefficients force B=cd; full Jacobi and Pfaffian: PASS')
    return matrices


def actual_casimir_identification(matrices):
    u, v = q*r/p, p*sigma/q
    diagonal = s.diag(1, q/p, sigma/q)
    cycle = s.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    family = [sparse.coordinates(point) for point in casimir.standard_same_family()]
    t0, r0, h0 = (u+v)/2, (u-v)/2, 1-(u-v)/2
    coordinates = [s.expand(sum(co*point[j] for co, point in zip((t0, r0, h0), family)))
                   for j in range(84)]
    standard = [sum((coordinates[10+8*i+j]*base.target[j] for j in range(8)),
                    s.zeros(3)) for i in range(8)]
    for actual, model in zip(matrices, standard):
        zero(diagonal*actual*diagonal.inv()-cycle*model*cycle.inv())
    pure_x = sum(co*mono for co, mono in zip(coordinates[:10], base.monomials))
    pure_y = sum(co*mono for co, mono in zip(coordinates[74:], base.monomials))
    zero([pure_x-c*d, pure_y-c*d, r0+h0-1])
    y = s.Matrix(s.symbols('y0:3'))
    for change in (diagonal, cycle):
        inv = change.inv()*y
        zero([change.det()*inv[0]*inv[1]*inv[2]-y[0]*y[1]*y[2]])
    print('Actual target diagonal and cyclic permutation identify every point with K_s: PASS')


def main():
    elimination()
    matrices = full_family()
    actual_casimir_identification(matrices)
    print('All three independent common-kernel square-zero boundary pencils are covered: PASS')


if __name__ == '__main__':
    main()
