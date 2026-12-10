"""Prescribed binary cubics and the fully logarithmic concurrent branch.

2026-12-10 / v0.64. All four coefficients of each pure binary cubic and
all four mixed coefficients remain symbolic. The manuscript supplies
the closed-component argument; this checker verifies the polynomial
Cartan deformation, its prescribed first jet, and the stabilizers used
in the branch reduction. No sampling is used for the universal claims.
"""
import sympy as s

from check_product_puremixed_rankthree import field, zero
from check_product_puremixed_spectral_cubic import BASIS
from check_product_order_two_pencil_tangent import jacobi
from check_product_concurrent_hamiltonian import a, b, c, d, skew


def commuting_pair(r, k, l, m, t):
    U = s.Matrix([[0, 1, 0],
                  [2*t*t*(r*r-k*m), t*r, t*k],
                  [t*t*(k*l-r*m), -t*m, -t*r]])
    V = s.Matrix([[0, 0, 1],
                  [t*t*(k*l-r*m), -t*m, -t*r],
                  [2*t*t*(m*m-r*l), t*l, t*m]])
    return U, V


def prescribed_jet():
    r, k, l, m, t = s.symbols('r k l m t')
    x0, x1, x2, z = s.symbols('x0 x1 x2 z')
    U, V = commuting_pair(r, k, l, m, t)
    zero(U*V-V*U)
    assert s.trace(U) == s.trace(V) == 0
    scale = s.diag(1, t, t)
    for W in (U, V):
        zero(W-t*scale*W.subs(t, 1)*scale.inv())
    x = s.Matrix([x0, x1, x2])
    cubic = s.expand(s.det(s.Matrix.hstack(x, U*x, V*x)))
    assert cubic.subs(t, 0) == 0
    quotient = s.Poly(cubic, t).exquo(s.Poly(t, t)).as_expr()
    expected = -l*x1**3-3*m*x1*x1*x2-3*r*x1*x2*x2-k*x2**3
    assert s.expand(quotient.subs(t, 0)-expected) == 0
    assert s.expand(U.subs({r: 0, k: 1, l: 1, m: 0, t: 1})
                    .charpoly(z).as_expr()-(z**3-1)) == 0

    # This cyclic permutation sends (E01,E02) to (E20,E21), hence to
    # (partial_b,a partial_b) in the standard affine chart.
    change = s.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    UU, VV = (change*W*change.inv() for W in (U, V))
    uu, vv = field(UU, a, b), field(VV, a, b)
    zero(uu.subs(t, 0)-s.Matrix([0, 1]))
    zero(vv.subs(t, 0)-s.Matrix([0, a]))
    wedge = s.expand(s.det(s.Matrix.hstack(uu, vv)))
    affine_jet = s.Poly(wedge, t).exquo(s.Poly(t, t)).as_expr().subs(t, 0)
    assert s.expand(affine_jet+l+3*m*a+3*r*a*a+k*a**3) == 0
    print('Commuting traceless pair, polynomial wedge/t, every binary '
          'cubic first jet, dense Cartan locus and affine transport PASS')


def universal_collinear_family():
    p, q = s.symbols('p0:4'), s.symbols('q0:4')
    z = s.symbols('z0:4')
    P = sum(p[i]*a**i for i in range(4))
    Q = sum(q[i]*c**i for i in range(4))
    F = z[0]+z[1]*c+z[2]*a+z[3]*a*c
    pi = skew((P, 0, 0, 0, F, Q))
    assert jacobi(pi) == [0]*4
    assert s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]
                    +pi[0, 3]*pi[1, 2]-P*Q) == 0
    print('Both arbitrary binary pure cubics and all four collinear '
          'mixed coefficients: full Jacobi and Pfaffian PASS')


def stabilizers():
    z = s.symbols('z0:8')
    M = sum((v*W for v, W in zip(z, BASIS)), s.zeros(3))
    X = field(M, c, d)
    div = s.diff(X[0], c)+s.diff(X[1], d)
    for pure, expected in ((c*(c-1), 2), (s.S.One, 5)):
        lie = s.expand(X[0]*s.diff(pure, c)+X[1]*s.diff(pure, d)-pure*div)
        equations = s.Poly(lie, c, d).coeffs()
        matrix, rhs = s.linear_eq_to_matrix(equations, z)
        assert rhs == s.zeros(rhs.rows, 1)
        assert 8-matrix.rank() == expected
        if expected == 2:
            assert matrix.nullspace() == [s.eye(8)[:, 3], s.eye(8)[:, 5]]
        else:
            # Five affine Hamilton fields, including translations.
            h = s.symbols('h0:5')
            H = s.Matrix([h[0]+h[2]*c+h[3]*d,
                          h[1]+h[4]*c-h[2]*d])
            assert s.diff(H[0], c)+s.diff(H[1], d) == 0
    print('Concurrent cubic stabilizer <partial_d,c partial_d> and '
          'triple-line affine Hamilton stabilizer dimensions 2/5 PASS')


def main():
    prescribed_jet()
    universal_collinear_family()
    stabilizers()


if __name__ == '__main__':
    main()
