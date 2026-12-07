"""Constant two-boundary triangle connections and the common-kernel component.

2026-12-07 / v0.39. Full cubic coefficient ideals over QQ, constant
normalizations, actual Poisson families, and exact tangent certificates.
"""
from argparse import ArgumentParser
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_triangle_one_boundary as ob
import check_product_triangle_minimal as minimal
import check_product_puremixed_ss as ss

a, b, c, d = ob.a, ob.b, ob.c, ob.d
E, third = ob.E, s.Rational(1, 3)
P, Q = E(0, 1), E(2, 1)
coords = (a, b, c, d)


def zero(values):
    assert all(s.cancel(s.expand(v)) == 0 for v in values)


def comm(A, H):
    return A*H-H*A


def bivector(A, H, P, Q, B, pure=a*b):
    pi = ob.base.bivector(a*A+P, b*H+Q, B)
    pi[0, 1], pi[1, 0] = pure, -pure
    return pi


def remaining(A, H, P, Q, B):
    return ob.coefficients([ob.lie(A, B), ob.lie(H, B),
                           ob.lie(P, B)-ob.wedge(A, P),
                           ob.lie(Q, B)-ob.wedge(H, Q)])


def same_ideal(actual, expected, variables):
    assert list(s.groebner(actual, *variables, domain=s.QQ,
                          order='grevlex')) == list(s.groebner(
                              expected, *variables, domain=s.QQ,
                              order='grevlex'))


def push(pi, forward, inverse):
    jac = s.Matrix(forward).jacobian(coords)
    return (jac*pi*jac.T).applyfunc(lambda f: s.cancel(
        f.subs(dict(zip(coords, inverse)), simultaneous=True)))


def target_push(pi, T):
    y = T*s.Matrix([1, c, d])
    z = T.inv()*s.Matrix([1, c, d])
    return push(pi, [a, b, y[1]/y[0], y[2]/y[0]],
                [a, b, z[1]/z[0], z[2]/z[0]])


def certificate(name, pi, rule, parameters, ranks, minors, show, scale=1):
    point = ob.shared.engine_bivector(scale*pi, rule)
    directions = [ob.shared.engine_bivector(scale*pi.diff(t), rule)
                  for t in parameters]
    assert not ob.engine.jacobi(point)
    J = s.Matrix(ob.engine.derivative_matrix(point))
    D = s.Matrix(ob.engine.parameter_matrix(point, directions+[point]))
    assert J*D == s.zeros(J.rows, D.cols)
    for label, mat, rank, minor in zip(('J', 'D'), (J, D), ranks, minors):
        assert DomainMatrix.from_Matrix(mat).convert_to(s.QQ).rank() == rank
        cert = ob.engine.rank_certificate(mat.tolist())
        assert cert[0] == rank and cert[3] == minor
        if show:
            print(name, label, cert, flush=True)
    print(name, 'QQ ranks', ranks, 'minors', minors, 'JD=0 PASS', flush=True)


def kernel_family(x, h, r=0, v=0, ell=0):
    A = s.diag(x, (1-x)/2, (-1-x)/2)+r*E(2, 0)
    H = s.diag(h, h-1, 1-2*h)+v*E(0, 2)
    return bivector(A, H, P, Q, -c*d+r*c/2-v*c*d*d/2+ell*c**3)


def sigma():
    return bivector(s.diag(1, 0, -1),
                    s.diag(third, -2*third, third),
                    P+Q, Q, -c*d)


def full_affine_reduction():
    # All 48 mixed coefficients and all ten second-pure coefficients remain.
    A, H, P0, Q0, R, S = ob.base.matrices[:6]
    U, V = a*A+P0+b*R, b*H+Q0+a*S
    curvature = a*b*(U.diff(a)+V.diff(b))-b*U-a*V+comm(V, U)
    expected = (comm(Q0, P0)
                +a*(comm(Q0, A)+comm(S, P0)-Q0)
                +b*(comm(H, P0)+comm(Q0, R)-P0)
                +a*a*(comm(S, A)-S)+b*b*(comm(H, R)-R)
                +a*b*(comm(H, A)+comm(S, R)))
    zero(curvature-expected)
    B = minimal.Bfull
    residual = [
        ob.lie(A, B)-ob.wedge(R, S),
        ob.lie(H, B)+ob.wedge(R, S),
        ob.lie(P0, B)-ob.wedge(A, P0)+ob.wedge(Q0, R),
        ob.lie(Q0, B)-ob.wedge(H, Q0)+ob.wedge(P0, S),
        ob.lie(R, B)-ob.wedge(A-H, R),
        ob.lie(S, B)+ob.wedge(A-H, S)]
    pi = ob.base.bivector(U, V, B)
    pi[0, 1], pi[1, 0] = a*b, -a*b
    actual = ob.base.jacobi(pi)
    zero(s.Matrix(actual[:2])-ob.field(curvature))
    zero([actual[2]-a*residual[0]-residual[2]-b*residual[4],
          actual[3]-b*residual[1]-residual[3]-a*residual[5]])
    print('Full affine infinity-log input: six matrix and six cubic identities, all 48+10 coefficients PASS')


def ordered_normalizations():
    # Full affine spaces for [A,Q]=-Q and [H,P]=P, followed by [H,A]=0.
    x, h, p, r, v, z, u, q = s.symbols('x h p r v z u q')
    A = s.Matrix([[x, p, 0], [0, (1-x)/2, 0],
                  [r, z, (-1-x)/2]])
    H = s.Matrix([[h, u, v], [0, h-1, 0], [0, q, 1-2*h]])
    zero(comm(A, Q)+Q)
    zero(comm(H, P)-P)
    general_vars = s.symbols('m0:8')
    general = sum((t*M for t, M in zip(general_vars, ob.base.target)),
                  s.zeros(3))
    for fixed, N, sign in [(A, Q, -1), (H, P, 1)]:
        matrix = s.linear_eq_to_matrix(list(comm(general, N)-sign*N),
                                       general_vars)[0]
        assert len(matrix.nullspace()) == 4
    # rv is a diagonal commutator coefficient. No division by a parameter.
    assert comm(H, A)[0, 0] == r*v
    alpha, beta = u+v*z, r*u-z
    T = s.eye(3)+alpha*P+beta*Q
    Ti = s.eye(3)-alpha*P-beta*Q
    zero(T*Ti-s.eye(3))
    zero(T*P*Ti-P)
    zero(T*Q*Ti-Q)
    modulus = s.groebner([r*v], r, v, u, z, x, h, p, q)
    for entry in [(T*A*Ti)[2, 1], (T*H*Ti)[0, 1]]:
        assert modulus.reduce(s.expand(entry))[1] == 0
    print('Ordered common-kernel pair: full grading spaces and division-free simultaneous shear PASS')


def kernel_ideal_and_families(show):
    x, h, p, r, v, q, ell = s.symbols('x h p r v q ell')
    A = s.Matrix([[x, p, 0], [0, (1-x)/2, 0],
                  [r, 0, (-1-x)/2]])
    H = s.Matrix([[h, 0, v], [0, h-1, 0], [0, q, 1-2*h]])
    B = minimal.Bfull
    actual = list(comm(H, A))+remaining(A, H, P, Q, B)
    expected = [p, q, r*v, r*(x-1), r*(h-third),
                v*(x+third), v*(h-1),
                minimal.q[9]*(x-1), minimal.q[9]*(h-1),
                minimal.q[9]*r, minimal.q[9]*v]
    pure = -c*d+r*c/2-v*c*d*d/2+minimal.q[9]*c**3
    expected += ob.coefficients([B-pure])
    same_ideal(actual, expected, (*minimal.q, x, h, p, r, v, q))
    for pi in [kernel_family(x, h), kernel_family(s.Integer(1), third, r),
               kernel_family(-third, s.Integer(1), 0, v),
               kernel_family(s.Integer(1), s.Integer(1), 0, 0, ell)]:
        zero(ob.base.jacobi(pi))
        minimal.global84(pi)
    # The whole diagonal plane lies in F4, at every x,h.
    diagonal = push(kernel_family(x, h),
                    [a/b, 1/b, 1/d, c/d],
                    [a/b, 1/b, d/c, 1/c])
    expected = ss.family().subs(dict(zip(
        ss.PARAMETERS, [(3*x-1)/2, 2-3*h, 1, -1, -1, 1])))
    zero(diagonal-expected)
    # Exchange the source boundaries, then a target coordinate permutation.
    exchanged = -push(kernel_family(-third, s.Integer(1), 0, v),
                      [-b, -a, c/d, 1/d], [-b, -a, c/d, 1/d])
    zero(exchanged-kernel_family(s.Integer(1), third, -v))
    # The r=2 point is the same as sigma by constant transformations.
    normalized = push(kernel_family(s.Integer(1), third, s.Integer(2)),
                      [a, -b, c, 1-d], [a, -b, c, 1-d])
    zero(normalized-sigma())
    print('Full common-kernel cubic ideal; four complete branches; F4 and K identities PASS')


def image_and_proportional(show):
    x, h, p, q, u, v, r, w = s.symbols('x h p q u v r w')
    Pi, Qi = E(0, 1), E(0, 2)
    A = s.Matrix([[x, p, q], [0, -1-2*x, r], [0, 0, 1+x]])
    H = s.Matrix([[h, u, v], [0, h-1, 0], [0, w, 1-2*h]])
    B = minimal.Bfull
    actual = list(comm(H, A))+remaining(A, H, Pi, Qi, B)
    pure = (3*x+2)*c*d+(p+u)*c*c*d-(q+v)*c*d*d
    expected = [h+x, r, w, p-(3*x+1)*u, v-(3*x+1)*q]
    expected += ob.coefficients([B-pure])
    same_ideal(actual, expected, (*minimal.q, x, h, p, q, u, v, r, w))
    rule = {h: -x, r: 0, w: 0, p: (3*x+1)*u, v: (3*x+1)*q}
    T = s.eye(3)+u*Pi-q*Qi
    diagA = s.diag(x, -1-2*x, 1+x)
    diagH = s.diag(-x, -x-1, 1+2*x)
    zero(T*A.subs(rule)*T.inv()-diagA)
    zero(T*H.subs(rule)*T.inv()-diagH)
    image_pi = bivector(diagA, diagH, Pi, Qi, (3*x+2)*c*d)
    zero(target_push(bivector(A.subs(rule), H.subs(rule), Pi, Qi,
                             pure.subs(rule)), T)-image_pi)
    zero(ob.base.jacobi(image_pi))
    certificate('common image', image_pi, {x: 1}, [x],
                (68, 16), (7, 24), show)
    # Proportional minimal pair: normalize K=(H-A)/2 to Himage.
    Hi = s.diag(2*third, -third, -third)
    C = s.diag(x, x, -2*x)+w*E(2, 1)
    A, H = C/2-Hi, C/2+Hi
    pure = w*c*c/2-3*x*c*d/2
    # Recover the proportional normal form from every grading, including its
    # nilpotent part; no semisimplicity assumption is made here.
    t, alpha, beta, gamma = s.symbols('t alpha beta gamma')
    Z = minimal.diagonal(t)+alpha*Pi+beta*Qi+gamma*E(2, 1)
    zero(comm(Z, Pi)-Pi)
    zero([ob.wedge(Z, Pi)-c*c*((1-t)*d+gamma*c)])
    T = s.eye(3)+alpha*Pi+beta*Qi
    zero(T*Z.subs({t: 1, gamma: 0})*T.inv()-Hi)
    zero(T*Pi*T.inv()-Pi)
    zs = s.symbols('z0:8')
    general = sum((z*M for z, M in zip(zs, ob.base.target)), s.zeros(3))
    mat = s.linear_eq_to_matrix(list(comm(general, Hi))+list(comm(general, Pi)), zs)[0]
    assert len(mat.nullspace()) == 2
    zero(comm(C, Hi))
    zero(comm(C, Pi))
    same_ideal(remaining(A, H, Pi, Pi, B),
               ob.coefficients([B-pure]), (*minimal.q, x, w))
    prop_pi = bivector(A, H, Pi, Pi, pure)
    zero(ob.base.jacobi(prop_pi))
    certificate('proportional minimal', prop_pi, {x: 4, w: 0}, [x],
                (68, 16), (61, 41), show, scale=6)
    print('Full image and proportional-minimal cubic ideals; all zero parameters retained PASS')


def regular_cases(show):
    x, k, ell, eps = s.symbols('x k ell epsilon')
    N = E(0, 1)+E(1, 2)
    H = s.diag(1, 0, -1)
    u, v = s.symbols('u v')
    Z = u*N+v*N*N/2
    T = s.eye(3)+Z+Z*Z/2
    Ti = s.eye(3)-Z+Z*Z/2
    zero(T*(H+u*N+v*N*N)*Ti-H)
    zero(T*N*Ti-N)
    zero(T*(N*N)*Ti-N*N)
    A = s.diag(x, -2*x-1, x+1)
    B = minimal.Bfull
    expected = ob.coefficients([B-(-c*d+(x+1)*c**3)])
    expected += [(x+1)*(2*x+1)]
    same_ideal(remaining(A, H, N, E(0, 2), B), expected,
               (*minimal.q, x))
    # A nonzero proportional regular pair is impossible.
    same_ideal(remaining(-H, H, N, N, B), [1], minimal.q)
    # For two regular independent elements, [A,Q]=-Q already fails.
    r, t = s.symbols('r t', nonzero=True)
    z = s.symbols('z0:2')
    diag = s.diag(z[0], z[1], -z[0]-z[1])
    same_ideal(list(comm(diag, N+N*N)+(N+N*N)), [1], z)
    pi = bivector(s.diag(-1, 1, 0), H, N,
                  E(0, 2)+eps*E(2, 1), -c*d, a*b+eps)
    zero(ob.base.jacobi(pi))
    minimal.global84(pi)
    certificate('regular triangle pencil', pi, {eps: 1}, [eps],
                (67, 17), (77, 93), show)
    print('Regular ordered pairs: two full solutions, exclusions, actual conic pencil PASS')


def new_component(show):
    pi = sigma()
    zero(ob.base.jacobi(pi))
    minimal.global84(pi)
    zero([ob.pfaffian(pi)-c*((a+c)*(b*d+c)-b*c)])
    certificate('K triangle', pi, {}, [], (68, 16), (92, 4), show)
    point = ob.shared.engine_bivector(pi, {})
    assert s.Matrix(8, 8, ob.engine.coordinates(point)[10:74]).rank() == 4
    assert ob.exact_rank(ob.engine.parameter_matrix(point, [])) == 15
    swapped = push(pi, [c, d, a, b], [c, d, a, b])
    exchanged = push(-swapped, [b/a, 1/a, 1/d, c/d],
                     [1/b, a/b, d/c, 1/c])
    zero(exchanged-pi)
    t = s.symbols('t', nonzero=True)
    root_pencil = 6*ob.minimal_family().subs(ob.x, 1)
    root_pencil[1, 3] += t*c
    root_pencil[3, 1] -= t*c
    zero(push(root_pencil/6, [a, 6*b/t, c, d],
              [a, t*b/6, c, d])-pi)
    for radical in [[E(1, 0), E(2, 0)], [P, Q]]:
        zero(comm(*radical))
        assert s.Matrix.hstack(*radical).rank() == 2
        assert 3-s.Matrix.vstack(*radical).rank() == 2
    print('K: mixed4, G15/scale16, common kernel on both sides, explicit factor exchange PASS')


def main(show=False):
    full_affine_reduction()
    ordered_normalizations()
    kernel_ideal_and_families(show)
    image_and_proportional(show)
    regular_cases(show)
    new_component(show)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
