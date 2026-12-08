"""Complete commuting nonzero triangle cross-coefficients.

2026-12-09 / v0.54. All ten second-pure coefficients and all sixteen
constant mixed coefficients are retained. Ideal equalities are over QQ;
the resulting tables concern closed points, not radicality of the scheme.
"""
import sympy as s

import check_product_triangle_one_boundary as ob
import check_product_triangle_minimal as minimal
import check_product_triangle_two_boundaries as two

a, b, c, d = ob.a, ob.b, ob.c, ob.d
E, comm, zero = ob.E, two.comm, two.zero
third = s.Rational(1, 3)
ps, qs = s.symbols('p0:8'), s.symbols('q0:8')
Pfull = sum((v*m for v, m in zip(ps, ob.base.target)), s.zeros(3))
Qfull = sum((v*m for v, m in zip(qs, ob.base.target)), s.zeros(3))


def complete_grading_spaces(A, H, R, S):
    variables = s.symbols('g0:8')
    general = sum((v*m for v, m in zip(variables, ob.base.target)), s.zeros(3))
    for fixed, residual in [(A, comm(S, general)-S),
                            (H, comm(general, R)-R)]:
        matrix = s.linear_eq_to_matrix(list(residual), variables)[0]
        assert len(matrix.nullspace()) == 4
        parameters = sorted(fixed.free_symbols, key=str)
        assert len(parameters) == 4
        assert s.Matrix(list(fixed)).jacobian(parameters).rank() == 4


def homogeneous_equations(A, H, R, S, B):
    return list(comm(H, A)+comm(S, R))+ob.coefficients([
        ob.lie(A, B)-ob.wedge(R, S),
        ob.lie(H, B)+ob.wedge(R, S),
        ob.lie(R, B)-ob.wedge(A-H, R),
        ob.lie(S, B)-ob.wedge(H-A, S)])


def constant_equations(A, H, R, S, B=0):
    return (list(comm(Qfull, Pfull))
            +list(comm(Qfull, A)+comm(S, Pfull)-Qfull)
            +list(comm(H, Pfull)+comm(Qfull, R)-Pfull)
            +ob.coefficients([
                ob.lie(Pfull, B)-ob.wedge(A, Pfull)+ob.wedge(Qfull, R),
                ob.lie(Qfull, B)-ob.wedge(H, Qfull)+ob.wedge(Pfull, S)]))


def bivector(A, H, R, S, P=None, Q=None, B=0):
    P = s.zeros(3) if P is None else P
    Q = s.zeros(3) if Q is None else Q
    pi = ob.base.bivector(a*A+P+b*R, b*H+Q+a*S, B)
    pi[0, 1], pi[1, 0] = a*b, -a*b
    return pi


def image_family(x, P=None, Q=None):
    return bivector(s.diag(x, -1-2*x, 1+x),
                    s.diag(-x, -x-1, 1+2*x),
                    E(0, 1), E(0, 2), P, Q)


def proportional_family(x, w=0, P=None, Q=None):
    C = s.diag(x, x, -2*x)+w*E(2, 1)
    return bivector(C/2-ob.Himage, C/2+ob.Himage,
                    E(0, 1), E(0, 1), P, Q)


def regular_exclusions():
    x = s.symbols('x')
    N = E(0, 1)+E(1, 2)
    # Commuting regular ordered pairs reduce to N/N or N/N^2.
    for A, S, variables in [(-ob.Hreg, N, minimal.q),
                            (s.diag(x, -2*x-1, x+1), N*N,
                             (*minimal.q, x))]:
        minimal.same_ideal(homogeneous_equations(
            A, ob.Hreg, N, S, minimal.Bfull), [1], variables)
    print('Commuting regular cross-coefficients: both full cubic ideals are unit ideals PASS')


def image_normalization_and_completion():
    x, h, p, q, u, v, r, w = s.symbols('x h p q u v r w')
    R, S = E(0, 1), E(0, 2)
    A = s.Matrix([[x, p, q], [0, -1-2*x, r], [0, 0, 1+x]])
    H = s.Matrix([[h, u, v], [0, h-1, 0], [0, w, 1-2*h]])
    zero(comm(S, A)-S)
    zero(comm(H, R)-R)
    complete_grading_spaces(A, H, R, S)
    actual = homogeneous_equations(A, H, R, S, minimal.Bfull)
    expected = [h+x, r, w, p-(3*x+1)*u, v-(3*x+1)*q, *minimal.q]
    minimal.same_ideal(actual, expected,
                       (*minimal.q, x, h, p, q, u, v, r, w))
    rule = {h: -x, r: 0, w: 0, p: (3*x+1)*u, v: (3*x+1)*q}
    T = s.eye(3)+u*R-q*S
    An = s.diag(x, -1-2*x, 1+x)
    Hn = s.diag(-x, -x-1, 1+2*x)
    zero(T*A.subs(rule)*T.inv()-An)
    zero(T*H.subs(rule)*T.inv()-Hn)
    zero(T*R*T.inv()-R)
    zero(T*S*T.inv()-S)
    expected = ([ps[i] for i in (0, 1, 2, 3, 4)]
                +[qs[i] for i in (0, 1, 2, 3, 5)]
                +[ps[5]+(3*x+2)*qs[6], (3*x+2)*ps[6],
                  (3*x+2)*qs[7], (3*x+2)*ps[7]-qs[4],
                  (3*x+1)*qs[4], (3*x+1)*(3*x+2)*qs[6],
                  qs[4]*qs[6]])
    minimal.same_ideal(constant_equations(An, Hn, R, S), expected,
                       (*ps, *qs, x))
    print('Common image: all gradings/B, division-free shear, all P,Q coefficient ideal PASS')


def kernel_normalization():
    x, h, p, q, u, v, r, z = s.symbols('x h p q u v r z')
    R, S = E(0, 1), E(2, 1)
    A = s.Matrix([[x, p, 0], [0, (1-x)/2, 0],
                  [r, z, (-1-x)/2]])
    H = s.Matrix([[h, u, v], [0, h-1, 0], [0, q, 1-2*h]])
    zero(comm(S, A)-S)
    zero(comm(H, R)-R)
    complete_grading_spaces(A, H, R, S)
    ell = minimal.q[9]
    pure = 3*(h-1)*c*d+3*(1-h)*z*c*c+3*(h-1)*u*c*c*d+ell*c**3
    expected = [r, v, x-2*h+1, p-(3*h-2)*u, q-(3*h-2)*z,
                3*(h-1)*(ell+3*(h-1)*u*z)-1]
    expected += ob.coefficients([minimal.Bfull-pure])
    minimal.same_ideal(homogeneous_equations(A, H, R, S, minimal.Bfull),
                       expected, (*minimal.q, x, h, p, q, u, v, r, z))
    rule = {r: 0, v: 0, x: 2*h-1, p: (3*h-2)*u, q: (3*h-2)*z}
    T = s.eye(3)+u*R-z*S
    An, Hn = s.diag(2*h-1, 1-h, -h), s.diag(h, h-1, 1-2*h)
    zero(T*A.subs(rule)*T.inv()-An)
    zero(T*H.subs(rule)*T.inv()-Hn)
    zero(T*R*T.inv()-R)
    zero(T*S*T.inv()-S)
    moved = two.target_push(bivector(A.subs(rule), H.subs(rule), R, S,
                                     B=pure), T)
    zero([moved[2, 3]-3*(h-1)*c*d-(ell+3*(h-1)*u*z)*c**3])
    # Homogenization c (3(h-1) z d + ell c^2) has a nonsingular conic:
    # h-1 and ell are both nonzero, and its symmetric matrix determinant is nonzero.
    e = s.symbols('e')
    conic = s.Matrix([[0, 0, 3*(h-1)/2], [0, e, 0],
                      [3*(h-1)/2, 0, 0]])
    assert s.factor(conic.det()) == -9*e*(h-1)**2/4
    print('Common kernel: all gradings/B, division-free shear, 3(h-1)ell=1 conic-line condition PASS')


def proportional_normalization_and_completion():
    x, w, t, u, v, z = s.symbols('x w t u v z')
    N = E(0, 1)
    K = minimal.diagonal(t)+u*N+v*E(0, 2)+z*E(2, 1)
    zero(comm(K, N)-N)
    zero([ob.wedge(K, N)-c*c*((1-t)*d+z*c)])
    T = s.eye(3)+u*N+v*E(0, 2)
    zero(T*K.subs({t: 1, z: 0})*T.inv()-ob.Himage)
    zero(T*N*T.inv()-N)
    C = s.diag(x, x, -2*x)+w*E(2, 1)
    zero(comm(C, N))
    zero(comm(C, ob.Himage))
    # This is the full simultaneous centralizer, including its nilpotent member.
    zz = s.symbols('z0:8')
    general = sum((q*m for q, m in zip(zz, ob.base.target)), s.zeros(3))
    mat = s.linear_eq_to_matrix(list(comm(general, N))
                               +list(comm(general, ob.Himage)), zz)[0]
    assert len(mat.nullspace()) == 2
    A, H = C/2-ob.Himage, C/2+ob.Himage
    minimal.same_ideal(homogeneous_equations(A, H, N, N, minimal.Bfull),
                       minimal.q, (*minimal.q, x, w))
    shear = s.eye(3)-w*E(2, 1)/(3*x)
    zero(shear*C*shear.inv()-s.diag(x, x, -2*x))
    zero(shear*N*shear.inv()-N)
    zero(shear*ob.Himage*shear.inv()-ob.Himage)
    expected = ([ps[i] for i in (0, 1, 2, 3, 5)]
                +[qs[i] for i in (0, 1, 2, 3, 5)]
                +[ps[4]+3*x*qs[7]/2, x*ps[6], x*qs[6],
                  3*x*ps[7]+2*qs[4], (3*x+2)*qs[4],
                  x*(3*x-2)*qs[7]])
    minimal.same_ideal(constant_equations(A.subs(w, 0), H.subs(w, 0), N, N),
                       expected, (*ps, *qs, x))
    minimal.same_ideal(constant_equations(A.subs({x: 0, w: 1}),
                                         H.subs({x: 0, w: 1}), N, N),
                       (*ps, *qs), (*ps, *qs))
    print('Proportional: all gradings/B, full P,Q ideals at w=0 and nilpotent C PASS')


def families_and_rank_two():
    x, w, t, u, p, q, r, s0 = s.symbols('x w t u p q r s0')
    radialP, radialQ = p*E(0, 1)+q*E(0, 2), r*E(0, 1)+s0*E(0, 2)
    families = [
        image_family(x),
        image_family(-2*third, radialP, radialQ),
        image_family(-third, -t*E(0, 2), t*E(1, 2)),
        image_family(-third, -u*E(2, 1), -u*E(0, 1)),
        proportional_family(x, w),
        proportional_family(0, 0, radialP, radialQ),
        proportional_family(2*third, 0, -t*E(1, 2), -t*E(0, 2)),
        proportional_family(-2*third, 0, -t*E(0, 2), t*E(1, 2))]
    for pi in families:
        zero(ob.base.jacobi(pi))
        minimal.global84(pi)
    for i in (1, 5):
        assert ob.pfaffian(families[i]) == 0
    zero(-two.push(families[6], [b, a, -c, -d], [b, a, -c, -d])-families[7])
    zero(-two.push(families[2], [b, a, -d, -c], [b, a, -d, -c])
         -families[3].subs(u, t))
    print('Eight complete normal families: global84 and full Jacobi; both radial cases rank2 PASS')
    print('The two image axes and the two proportional axes: actual source/target exchange identities PASS')


def main():
    regular_exclusions()
    image_normalization_and_completion()
    kernel_normalization()
    proportional_normalization_and_completion()
    families_and_rank_two()


if __name__ == '__main__':
    main()
