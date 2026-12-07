"""A regular constant boundary and one arbitrary affine cross coefficient.

2026-12-08 / v0.40. Full coefficient ideal over QQ, all closed-point
branches, two mixed-rank-five orbit components, and their intrinsic
boundary distinction. No nonzero parameter is discarded in the reduction.
"""
from argparse import ArgumentParser

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product_triangle_two_boundaries as tb

ob = tb.ob
a, b, c, d = tb.coords
E, comm, zero = ob.E, tb.comm, tb.zero
N = E(0, 1)+E(1, 2)
A = -ob.Hreg
half = s.Rational(1, 2)


def rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def affine(A0, H, P, Q, R, B):
    pi = ob.base.bivector(a*A0+P+b*R, b*H+Q, B)
    pi[0, 1], pi[1, 0] = a*b, -a*b
    return pi


def normal(h, k, q, r, t):
    return affine(A, s.diag(h, k, -h-k), q*N*N, N,
                  r*E(0, 1)+t*E(1, 2),
                  (2*h+k)*c*d-(h+k)*c**3)


def normalizations():
    # Every grading of a regular nilpotent is Hreg plus its full centralizer.
    u, v, p, q, h, k = s.symbols('u v p q h k')
    variables = s.symbols('m0:8')
    general = sum((x*M for x, M in zip(variables, ob.base.target)), s.zeros(3))
    for fixed, residual in [
        (ob.Hreg+u*N+v*N*N, comm(general, N)-N),
        (p*N+q*N*N, comm(general, N)),
        (s.diag(h, k, -h-k), comm(general, A)),
    ]:
        matrix, _ = s.linear_eq_to_matrix(list(residual), variables)
        assert len(matrix.nullspace()) == 2
        if fixed == ob.Hreg+u*N+v*N*N:
            zero(comm(fixed, N)-N)
        elif fixed == p*N+q*N*N:
            zero(comm(fixed, N))
        else:
            zero(comm(fixed, A))
    Z = u*N+v*N*N/2
    T, Ti = s.eye(3)+Z+Z*Z/2, s.eye(3)-Z+Z*Z/2
    zero(T*Ti-s.eye(3))
    zero(T*(-ob.Hreg-u*N-v*N*N)*Ti-A)
    zero(T*N*Ti-N)
    zero(T*(p*N+q*N*N)*Ti-(p*N+q*N*N))
    print('Full regular grading/centralizer spaces and constant normalization PASS', flush=True)


def coefficient_ideal():
    h, k, p, q = s.symbols('h k p q')
    rv = s.symbols('r0:8')
    H, P = s.diag(h, k, -h-k), p*N+q*N*N
    R = sum((v*M for v, M in zip(rv, ob.base.target)), s.zeros(3))
    B = tb.minimal.Bfull
    actual = list(comm(H, P)+comm(N, R)-P)+list(comm(H, R)-R)
    actual += ob.coefficients([
        ob.lie(A, B), ob.lie(H, B),
        ob.lie(P, B)-ob.wedge(A, P)+ob.wedge(N, R),
        ob.lie(N, B)-ob.wedge(H, N),
        ob.lie(R, B)-ob.wedge(A-H, R),
    ])
    # In target basis, R=r E01+t E12 means r=-r6 and t=r4.
    expected = [p]+[rv[i] for i in (0, 1, 2, 3, 5, 7)]
    expected += ob.coefficients([B-((2*h+k)*c*d-(h+k)*c**3)])
    expected += [k*(h+k), rv[6]*(h-k-1), rv[4]*(h+1),
                 rv[4]*(k-1), q*(2*h+k-1)+rv[6]+rv[4]]
    tb.same_ideal(actual, expected, (*tb.minimal.q, *rv, p, q, h, k))
    # Check the reduced system independently using the full four Jacobi entries.
    r, t = s.symbols('r t')
    residual = [k*(h+k), r*(h-k-1), t*(h+1), t*(k-1),
                q*(2*h+k-1)-r+t]
    # The manuscript also gives a direct elimination, with constant divisions
    # only, rather than relying solely on a Groebner comparison.
    w = s.symbols('w')
    pre_R = p*(H+A)+r*E(0, 1)+t*E(1, 2)+w*N*N
    pure = (2*h+k)*c*d-(h+k)*c**3
    zero(comm(H, P)+comm(N, pre_R)-P
         -(q*(2*h+k-1)-r+t)*N*N)
    zero([ob.lie(P, pure)-ob.wedge(A, P)+ob.wedge(N, pre_R)
          -(4*p*d*d-2*p*c*c*d-w*d**3
            +(q*(2*h+k-1)-r+t)*c*d*d)])
    zero([ob.lie(H, pure)+3*k*(h+k)*c**3])
    actual_jacobi = [co for value in ob.base.jacobi(normal(h, k, q, r, t))
                     for co in s.Poly(s.expand(value), a, b, c, d).coeffs()]
    tb.same_ideal(actual_jacobi, residual, (h, k, q, r, t))
    tb.same_ideal(residual+[q], [q, r, t, k*(h+k)], (h, k, q, r, t))
    normalized = [f.subs(q, 1) for f in residual]
    points = s.solve_poly_system(normalized, h, k, r, t)
    expected_points = [(half, 0, 0, 0), (1, 0, 1, 0),
                       (1, -1, 0, 0), (half, -half, -half, 0),
                       (-1, 1, 0, 2)]
    assert set(points) == set(expected_points)
    jac = s.Matrix(normalized).jacobian((h, k, r, t))
    for point in points:
        assert rank(jac.subs(dict(zip((h, k, r, t), point)))) == 4
    print('Full 8 R + 10 B coefficient ideal; q=0 retained; exactly five q=1 points PASS', flush=True)


def branches_and_conic_pencil():
    q, h, lam, eps = s.symbols('q h lambda epsilon')
    branches = [(half, 0, 0, 0), (1, 0, q, 0), (1, -1, 0, 0),
                (half, -half, -q/2, 0), (-1, 1, 0, 2*q)]
    for hh, kk, rr, tt in branches:
        pi = normal(s.sympify(hh), s.sympify(kk), q, rr, tt)
        zero(ob.base.jacobi(pi))
        tb.minimal.global84(pi)
        moved = tb.push(pi, [lam*a, b, c, d], [a/lam, b, c, d])
        zero(moved-pi.subs(q, lam*q))
    for kk in (0, -h):
        pi = normal(h, kk, 0, 0, 0)
        zero(ob.base.jacobi(pi))
        tb.minimal.global84(pi)
    # The exceptional orbit is a limit of conic+secant first pure curves.
    zeta = normal(-s.Integer(1), s.Integer(1), s.Integer(1), 0, s.Integer(2))
    delta = s.zeros(4)
    for ij, value in [((0, 1), -half), ((0, 2), -1), ((0, 3), b-c/2)]:
        delta[ij] = value
        delta[ij[1], ij[0]] = -value
    pencil = zeta+eps*delta
    zero(ob.base.jacobi(pencil))
    tb.minimal.global84(pencil)
    assert pencil[0, 1] == a*b-eps/2 and pencil[2, 3] == -c*d
    # Smoothness of x1*x2-epsilon*x0^2/2 for epsilon != 0.
    conic_matrix = s.Matrix([[-eps/2, 0, 0], [0, 0, half], [0, half, 0]])
    assert s.factor(conic_matrix.det()) == eps/8
    print('Every branch global/Poisson; all-q normalization; exceptional conic pencil PASS', flush=True)


def certificate(name, matrix, expected, minor, show):
    matrix = s.Matrix(matrix)
    cert = ob.engine.rank_certificate(matrix.tolist())
    assert rank(matrix) == expected and cert[0] == expected
    if minor is not None:
        assert cert[3] == minor
    print(name, 'QQ rank', expected, 'minor', cert[3], 'mod101 PASS', flush=True)
    if show:
        print(' rows:', cert[1], '\n columns:', cert[2], flush=True)


def component(show):
    chi = 2*normal(half, -half, s.Integer(1), -half, 0)
    six = [2*a*b, 2*a*c+b*c*c-2*c*d, 4*a*d+b*c*d-2*d*d,
           -2*b*c-2*c*c+2*d, -b*d-2*c*d, c*d]
    zero([chi[ij]-value for ij, value in zip(ob.engine.PAIRS, six)])
    zero(ob.base.jacobi(chi))
    point = ob.shared.engine_bivector(chi, {})
    assert not ob.engine.jacobi(point)
    J = s.Matrix(ob.engine.derivative_matrix(point))
    D = s.Matrix(ob.engine.parameter_matrix(point, [point]))
    assert J*D == s.zeros(160, 17)
    certificate('Q_x triangle full Jacobi', J, 68, 39, show)
    certificate('Q_x triangle actual G+scale', D, 16, 98, show)
    assert rank(ob.engine.parameter_matrix(point, [])) == 15
    mixed = s.Matrix(8, 8, ob.engine.coordinates(point)[10:74])
    certificate('Q_x triangle mixed', mixed, 5, 77, show)
    pf = -d*(4*a*b*c+4*a*c*c-8*a*d+b*b*c*c-4*b*c*d+4*d*d)
    zero([ob.pfaffian(chi)-pf])
    assert pf.subs({a: 0, b: 0, c: 0, d: 1}) == -4
    assert chi[0, 1] == 2*a*b and chi[2, 3] == c*d
    print('New orbit component: full tangent 16, G orbit 15, mixed5, Pf nonzero PASS', flush=True)


def boundary_distinction():
    # All three SOURCE boundary normal components. At infinity these vanish,
    # as every source mixed vector field in both displays is affine linear.
    q_U = a*A+N*N-b*E(0, 1)/2
    q_V = b*s.diag(half, -half, 0)+N
    q_pi = affine(A, s.diag(half, -half, 0), N*N, N, -E(0, 1)/2, c*d/2)
    p_A = s.diag(half, 0, -half)
    p_H = s.diag(ob.third, -2*ob.third, ob.third)
    p_U = a*p_A+E(0, 1)+E(2, 1)
    p_V = b*p_H+a*E(2, 0)+2*E(2, 1)
    p_pi = ob.base.bivector(p_U, p_V, -c*d/2)
    p_pi[0, 1], p_pi[1, 0] = a*b, -a*b
    old = ob.minimal_family().subs(ob.x, half)
    old[1, 3] += a+2*c
    old[3, 1] -= a+2*c
    zero(p_pi-old)
    for U, V, expected in [(q_U, q_V, (1, 2, 0)), (p_U, p_V, (1, 1, 0))]:
        normal_a, normal_b = U.subs(a, 0), V.subs(b, 0)
        assert normal_a.rank() == expected[0] and normal_b.rank() == expected[1]
        zero(normal_a**3)
        zero(normal_b**3)
        # u=1/a, v=b/a; normal along u=0 is -u^2 U(1/u,v/u).
        uu, vv = s.symbols('boundary_u boundary_v')
        at_infinity = (-uu**2*U.subs({a: 1/uu, b: vv/uu}, simultaneous=True)).applyfunc(s.expand)
        zero(at_infinity.subs(uu, 0))
    zero((q_U.subs(a, 0))**2)
    assert q_V.subs(b, 0)**2 != s.zeros(3)
    zero((p_U.subs(a, 0))**2)
    zero((p_V.subs(b, 0))**2)
    zero(q_pi-normal(half, -half, s.Integer(1), -half, 0))
    # The old representative is in the P_x dense orbit: scale by 1/6,
    # then b -> 6b, starting from eta_{1/2,1}=6 omega_{1/2}+delta.
    old_integer = 6*ob.minimal_family().subs(ob.x, half)
    old_integer[1, 3] += a+2*c
    old_integer[3, 1] -= a+2*c
    zero(tb.push(old_integer/6, [a, 6*b, c, d], [a, b/6, c, d])-p_pi)
    print('Intrinsic source boundary ranks Q={0,1,2}, P={0,1,1}; all three boundaries PASS', flush=True)


def main(show=False):
    normalizations()
    coefficient_ideal()
    branches_and_conic_pencil()
    component(show)
    boundary_distinction()


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
