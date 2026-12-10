"""All parameters of the common-kernel triple-line Phi_0 lie in K_s.

2026-12-10 / v0.67. Exact QQ identities, with no parameter specialization
except the explicitly stated nonzero differential determinant.  The proof
uses the existing same-Casimir component, a regular projective contraction,
and dominance of an actual affine SL2 action; it makes no local-ring claim.
"""
import sympy as s
import check_product_tripleline_common_kernel as old
import check_product_casimir_components as casimir
import check_product_triangle_pure_reduction as triangle

base, engine = old.base, old.highest.sparse
a, b, c, d = base.coords
m, h, r, z, v, w = s.symbols('m h r z v w')
parameters = (m, h, r, z, v, w)
x, y, T, mu = s.symbols('x y T mu')
zero = base.zero


def wedge(left, right):
    return left*right.T-right*left.T


def symmetric_matrix(p):
    mm, hh, rr, zz, vv, ww = p
    F = x*x+mm*x+rr*y+rr*(hh-ww)+vv*(mm-vv)
    G = x*y+ww*x+vv*y+vv*ww-rr*zz
    H = y*y+zz*x+hh*y+ww*(hh-ww)+zz*(mm-vv)
    return s.Matrix([[F, G], [G, H]])


def symmetric_bivector(p):
    Q = symmetric_matrix(p).subs({x: a-c, y: b-d}, simultaneous=True)
    pi = s.zeros(4)
    values = (1, -Q[0, 0], 1-Q[0, 1], -1-Q[0, 1], -Q[1, 1], 1)
    for ij, value in zip(engine.PAIRS, values):
        pi[ij], pi[ij[::-1]] = value, -value
    return pi


def pushforward(pi, forward, inverse):
    """Push a bivector by the specified rational coordinate map."""
    J = forward.jacobian(base.coords)
    result = (J*pi*J.T).applyfunc(s.cancel)
    return result.subs(inverse, simultaneous=True).applyfunc(s.cancel)


def normal_form():
    matrices, B = old.normal_family(0)
    rule = {old.m2: m, old.h5: h, old.r2: r,
            old.s5: z, old.r5: v, old.s2: w}
    pi = old.bivector([M.subs(rule, simultaneous=True) for M in matrices], B)
    forward = s.Matrix([a, b, -1/d, -c/d])
    inverse = {a: a, b: b, c: d/c, d: -1/c}
    sigma = symmetric_bivector(parameters)
    zero(pushforward(pi, forward, inverse)-sigma)
    zero(base.jacobi(sigma))
    old.known.global_coefficients(sigma, parameters)
    print('All six parameters: actual target projectivity, symmetric form, '
          'Jacobi and global coefficients: PASS', flush=True)


def diagonal_field(matrix):
    fc, fd = triangle.field(matrix)
    return s.Matrix([fc.subs({c: a, d: b}, simultaneous=True),
                     fd.subs({c: a, d: b}, simultaneous=True), fc, fd])


def standard_terms(fields):
    R = (wedge(fields[2], fields[6])+wedge(fields[3], fields[7])
         +wedge(fields[4], fields[5]))
    H = wedge(fields[0], fields[1])
    return R, H


def projective_pair(matrix):
    out = []
    for u, vv in ((a, b), (c, d)):
        q = matrix*s.Matrix([1, u, vv])
        out.extend((q[1]/q[0], q[2]/q[0]))
    return s.Matrix(out)


def contraction():
    C = wedge(s.Matrix([c-a, d-b, 0, 0]), s.Matrix([0, 0, a-c, b-d]))
    fields = [diagonal_field(X) for X in base.target]
    R0, H0 = standard_terms(fields)
    for actual, expected in zip((C, R0, H0), casimir.standard_same_family()):
        assert old.regular.dictionary(actual.applyfunc(s.expand)) == expected

    N = s.Matrix([[1, T, 0], [1, 0, T], [1, -T, -T]])
    assert N.det() == 3*T*T
    Ni = N.inv()
    transformed = [diagonal_field(Ni*X*N) for X in base.target]
    scaled_fields = [(T*D).applyfunc(s.cancel) for D in transformed]
    residues = [(-1, 2), (-1, -1), (-1, 2), (-1, -1),
                (-1, 2), (-1, -1), (-2, 1), (-2, 1)]
    for D, (u0, v0) in zip(scaled_fields, residues):
        for entry in D:
            s.Poly(entry, *base.coords, T, domain=s.QQ)
        zero(D.subs(T, 0)-s.Matrix([u0, v0, u0, v0])/3)
    scaled_R, scaled_H = standard_terms(scaled_fields)
    zero((scaled_R-scaled_H).subs(T, 0))
    forward = projective_pair(Ni)
    inverse = dict(zip(base.coords, projective_pair(N)))
    J = forward.jacobian(base.coords)
    for before, after in zip(fields, transformed):
        actual = (J*before).applyfunc(s.cancel)
        actual = actual.subs(inverse, simultaneous=True).applyfunc(s.cancel)
        zero(actual-after)
    zero(pushforward(C, forward, inverse)-C)
    R, H = standard_terms(transformed)
    linear_limit = (T*(R-H)).applyfunc(s.cancel).subs(T, 0)
    constant_limit = (3*T*T*H).applyfunc(s.cancel).subs(T, 0)
    X, Y = a-c, b-d
    for ij, ll, cc in zip(engine.PAIRS,
                         (0, (10*X-4*Y)/9, (-2*X+8*Y)/9,
                          (-2*X+8*Y)/9, (4*X+2*Y)/9, 0),
                         (1, 0, 1, -1, 0, 1)):
        zero([linear_limit[ij]-ll, constant_limit[ij]-cc])
    pi = (C+T*mu*(R-H)+3*T*T*H).applyfunc(s.cancel)
    for ij in engine.PAIRS:
        # This fails for any uncancelled pole, including a pole at T=0.
        s.Poly(pi[ij], *base.coords, T, mu, domain=s.QQ)
    zero([pi[0, 1]+(1+T*a)*(1+T*b)*(T*a+T*b-1),
          pi[2, 3]+(1+T*c)*(1+T*d)*(T*c+T*d-1)])
    zero(base.jacobi(pi))
    old.known.global_coefficients(pi, (T, mu))
    q = mu*s.Matrix([-10, -2, 4, -4, -8, 2])/9
    limit = pi.subs(T, 0)
    zero(limit-symmetric_bivector(q))
    pf = limit[0, 1]*limit[2, 3]-limit[0, 2]*limit[1, 3]+limit[0, 3]*limit[1, 2]
    pf = pf.subs({c: a-x, d: b-y}, simultaneous=True)
    zero([pf-2*mu*(x-y)*(x+2*y)*(-2*mu+2*x+y)/9])
    print('Existing same-Casimir basis and all eight N_T^-1 X N_T fields; '
          'actual projective Casimir invariance: PASS', flush=True)
    print('Contraction: all coefficients polynomial over QQ[T,mu], '
          'universal Jacobi/globality, pure cubics, full mu-line limit '
          'and Pfaffian: PASS', flush=True)
    return q


def affine_action(q):
    dx, dy, t = s.symbols('dx dy t')
    ell = s.symbols('ell', nonzero=True)
    actions = [
        ('translations', s.eye(2), s.Matrix([dx, dy]),
         [m-2*dx, h-2*dy, r, z, v-dx, w-dy]),
        ('diagonal', s.diag(ell, 1/ell), s.zeros(2, 1),
         [ell*m, h/ell, ell**3*r, z/ell**3, ell*v, w/ell]),
        ('upper', s.Matrix([[1, t], [0, 1]]), s.zeros(2, 1),
         [m+2*t*w+t*t*z, h-t*z,
          r+t*(2*v-m)+t*t*(h-2*w)-t**3*z, z,
          v+t*(h-w)-t*t*z, w+t*z]),
        ('lower', s.Matrix([[1, 0], [t, 1]]), s.zeros(2, 1),
         [m-t*r, h+2*t*v+t*t*r, r,
          z+t*(2*w-h)+t*t*(m-2*v)-t**3*r,
          v+t*r, w+t*(m-v)-t*t*r])]
    J = s.Matrix([[0, 1], [-1, 0]])
    Q = symmetric_matrix(parameters)
    for name, L, shift, pp in actions:
        assert L.det() == 1
        zero(L*J*L.T-J)
        inv = L.inv()*(s.Matrix([x, y])-shift)
        actual = L*Q.subs({x: inv[0], y: inv[1]}, simultaneous=True)*L.T
        zero(actual-symmetric_matrix(pp))
        print('Finite affine SL2 action, '+name+': PASS', flush=True)

    # These are derivatives of the finite formulas just checked, not
    # independently prescribed vectors.
    trans, diag, upper, lower = [s.Matrix(action[3]) for action in actions]
    columns = [trans.diff(dx), trans.diff(dy), diag.diff(ell).subs(ell, 1),
               upper.diff(t).subs(t, 0), lower.diff(t).subs(t, 0), q.diff(mu)]
    point = dict(zip(parameters, q.subs(mu, 1)))
    differential = s.Matrix.hstack(*columns).subs(point, simultaneous=True)
    assert differential.det() == s.Rational(32, 9)
    print('Differential at mu=1, columns tx,ty,diag,upper,lower,mu:')
    print(differential)
    print('Exact determinant 32/9: dominant saturation of the six-parameter family.', flush=True)


def main():
    normal_form()
    q = contraction()
    affine_action(q)
    print('All Phi_0 parameters lie in K_s by the explicit contraction, '
          'dominance and closedness; see '
          'thm:product-tripleline-kernel-zero-membership. No new component '
          'or local-ring assertion.', flush=True)


if __name__ == '__main__':
    main()
