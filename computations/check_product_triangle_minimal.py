"""All minimal one-dimensional nonlogarithmic triangle boundaries.

2026-12-07 / v0.38. Exact coefficient ideals and actual Poisson deformations.
The resonant semisimple t=0 branch is checked in triangle_one_boundary.
"""
import sympy as s
import check_product_triangle_one_boundary as ob

a, b, c, d = ob.a, ob.b, ob.c, ob.d
E = ob.E
P, R, S = E(0, 1), E(0, 2), E(2, 1)
q = s.symbols('q0:10')
monomials = [1, d, c, d*d, c*d, c*c, d**3, c*d*d, c*c*d, c**3]
Bfull = sum(v*m for v, m in zip(q, monomials))


def zero(values):
    assert all(s.cancel(s.expand(v)) == 0 for v in values)


def global84(pi):
    sparse = {ij: {mon: value for mon, value in
                  s.Poly(s.expand(pi[ij]), a, b, c, d).terms() if value}
              for ij in ob.engine.PAIRS if pi[ij] != 0}
    ob.engine.coordinates(sparse)


def diagonal(t):
    return s.diag((t+1)/3, (t-2)/3, (1-2*t)/3)


def same_ideal(actual, expected, variables):
    assert list(s.groebner(actual, *variables, domain=s.QQ, order='grevlex')) == \
        list(s.groebner(expected, *variables, domain=s.QQ, order='grevlex'))


def grading_normal_forms():
    t, u, v, w = s.symbols('t u v w')
    variables = s.symbols('m0:8')
    m0, m1, m2, m3, m4, m5, m6, m7 = variables
    general = s.Matrix([[m0, m2, m3], [m4, m1, m5],
                        [m6, m7, -m0-m1]])
    solution = next(iter(s.linsolve(list(general*P-P*general-P), variables)))
    solved = general.subs(dict(zip(variables, solution)))
    zero(solved-(s.diag(m1+1, m1, -2*m1-1)+m2*P+m3*R+m7*S))
    H = diagonal(t)+u*P+v*R+w*S
    zero(H*P-P*H-P)
    # BCH is finite in the Heisenberg centralizer of P.
    for value, rr, ss, expected in [
        (None, v/t, w/(1-t), diagonal(t)),
        (s.Integer(0), 0, w, diagonal(s.Integer(0))+v*R),
        (s.Integer(1), v, 0, diagonal(s.Integer(1))+w*S),
    ]:
        h = H if value is None else H.subs(t, value)
        tv = t if value is None else value
        zz = u+rr*w-ss*v+rr*ss*(2*tv-1)/2
        n = rr*R+ss*S+zz*P
        transform = s.eye(3)+n+n*n/2
        inverse = s.eye(3)-n+n*n/2
        zero(transform*inverse-s.eye(3))
        zero(transform*P*inverse-P)
        zero(transform*h*inverse-expected)
    zero([ob.wedge(H, P)-c*c*((1-t)*d+w*c)])
    print('All gradings [H,P]=P; P-preserving normalizations; proportional-pair constraint: PASS')


def semisimple_systems():
    t, x, y, z, w = s.symbols('t x y z w')
    A = s.diag(x, y, -x-y)
    actual = ob.remaining(A, diagonal(t), P, s.zeros(3), Bfull)
    expected = [q[0], q[1], q[2], q[3], q[5], q[8], q[4]+x+2*y,
                (t-2)*q[9], (1-2*t)*q[6], t*q[7],
                y*q[9], (x+y)*q[6], (2*x+y)*q[7]]
    same_ideal(actual, expected, (*q, t, x, y))
    # At t=1 all matrices commuting with H have this full block form.
    Aimage = s.Matrix([[x, 0, 0], [0, y, z], [0, w, -x-y]])
    pure = w*c*c-(x+2*y)*c*d-z*d*d
    actual = ob.remaining(Aimage, diagonal(s.Integer(1)), P, s.zeros(3), Bfull)
    same_ideal(actual, ob.coefficients([Bfull-pure]), (*q, x, y, z, w))
    ratio = s.symbols('ratio')
    pi = ob.bivector(Aimage, diagonal(s.Integer(1)), P, ratio*P, pure)
    zero(ob.base.jacobi(pi))
    assert ob.pfaffian(pi) == 0
    # The two cubic additions have an irreducible parameter plane each.
    ell = s.symbols('ell')
    for tv, av, bv in [
        (s.Integer(2), s.diag(x, 0, -x), -x*c*d+ell*c**3),
        (s.Rational(1, 2), s.diag(x, -x, 0), x*c*d+ell*d**3),
    ]:
        pi = ob.bivector(av, diagonal(tv), P, s.zeros(3), bv)
        zero(ob.base.jacobi(pi))
        global84(pi)
    print('All diagonal coefficient ideals; t=1 full block and Pf=0; cubic addition branches: PASS')


def nonsemisimple_systems():
    x, y, z = s.symbols('x y z')
    H1 = diagonal(s.Integer(1))+S
    A1 = s.diag(-2*y, y, y)+z*S
    H0 = diagonal(s.Integer(0))+R
    A0 = s.diag(x, -2*x, x)+z*R
    # The displayed two-parameter spaces are the full centralizers.
    variables = s.symbols('m0:8')
    general = sum((v*m for v, m in zip(variables, ob.base.target)), s.zeros(3))
    for H, basis in [(H1, [s.diag(-2, 1, 1), S]),
                     (H0, [s.diag(1, -2, 1), R])]:
        matrix = s.linear_eq_to_matrix(list(H*general-general*H), variables)[0]
        assert len(matrix.nullspace()) == 2
        for av in basis:
            zero(H*av-av*H)
    same_ideal(ob.remaining(A1, H1, P, s.zeros(3), Bfull),
               ob.coefficients([Bfull-z*c*c]), (*q, y, z))
    same_ideal(ob.remaining(A0, H0, P, s.zeros(3), Bfull),
               [x]+[q[i] for i in range(10) if i != 7], (*q, x, z))
    print('Both nonsemisimple resonances: full centralizers and full cubic ideals: PASS')


def jordan_deformations():
    e, y, z, h = s.symbols('epsilon y z h')
    H1 = diagonal(1+e)+S
    A1 = s.diag(-2*y+e*z, y, y-e*z)+z*S
    B1 = z*c*c-e*z*c*d
    H0 = diagonal(e)+R
    A0 = s.diag(e*(2*z+h)/3, -e*(z+2*h)/3, e*(h-z)/3)+z*R
    B0 = h*c*d*(e+d)
    for H, A, B in [(H1, A1, B1), (H0, A0, B0)]:
        zero(H*A-A*H)
        zero(H*P-P*H-P)
        zero(ob.remaining(A, H, P, s.zeros(3), B))
        pi = ob.bivector(A, H, P, s.zeros(3), B)
        zero(ob.base.jacobi(pi))
        global84(pi)
    # In the generic fibers, the same constant conjugacy diagonalizes H and A.
    for H, A, B, nilpotent, coefficient, tv in [
        (H1, A1, B1, S, -1/e, 1+e),
        (H0, A0, B0, R, 1/e, e),
    ]:
        transform = s.eye(3)+coefficient*nilpotent
        inverse = s.eye(3)-coefficient*nilpotent
        zero(transform*H*inverse-diagonal(tv))
        transformed = transform*A*inverse
        zero([transformed[i, j] for i in range(3) for j in range(3) if i != j])
        zero(transform*P*inverse-P)
    print('Actual universal Poisson deformations of both Jordan cases into the diagonal F3 locus: PASS')


if __name__ == '__main__':
    grading_normal_forms()
    semisimple_systems()
    nonsemisimple_systems()
    jordan_deformations()
    print('PASS: all remaining minimal one-dimensional boundary cases.')
