"""Remaining regular-P families: exact component membership.

2026-12-08 / v0.50. Python 3 + SymPy. A0 is assigned to F4 and
C main to B^triangle, with the exceptional parameter values retained.
The C family also has a division-free normalization and a projective
contraction retaining both parameters of its normalized main branch.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_highest_regular_p as r
from check_product_doubleline_highest_proportional import move

g, base, regular, engine = r.g, r.base, r.regular, r.engine
a, b, c, d = base.coords


def complete_P_normalization():
    alpha, lam, gamma, delta = s.symbols('alpha lam gamma delta')
    unknown, variables = g.generic('p')
    linear, rhs = s.linear_eq_to_matrix(list(g.comm(r.K, unknown)), variables)
    assert linear.rank() == 4 and rhs == s.zeros(9, 1)
    P = g.projective(p0=alpha, p1=lam, q0=gamma, q1=delta)
    base.zero(g.comm(r.K, P))

    def tensor(Q):
        return regular.pi_matrix(a*a*r.K, a*Q+a*b*r.K, 0)

    # These are coordinate identities; the test tensor need not be Poisson.
    initial = tensor(P)
    shifted = move(initial, [a, b, c+alpha/lam, d-delta*c/lam],
        [a, b, c-alpha/lam, d+delta*(c-alpha/lam)/lam])
    nu = gamma-alpha*delta/lam
    shifted = move(shifted, [a, b+nu, c, d], [a, b-nu, c, d])
    normalized = move(shifted, [lam*a, b, c, lam*d],
                       [a/lam, b, c, d/lam])
    base.zero(normalized-tensor(g.projective(p1=1)))
    nilpotent = move(initial.subs(lam, 0), [a, b+gamma, c, d],
                     [a, b-gamma, c, d])
    for rule, A, C, target in (
        ({}, alpha*delta, delta, r.P),
        ({delta: 0}, alpha, 1, g.projective(p0=1)),
        ({alpha: 0}, 1, delta, g.projective(q1=1))):
        normalized = move(nilpotent.subs(rule), [A*a, b, C*c, A*d],
                           [a/A, b, c/C, d/A])
        base.zero(normalized-tensor(target))
    base.zero(nilpotent.subs({alpha: 0, delta: 0})-tensor(s.zeros(3)))
    print('Complete P centralizer: four-dimensional kernel and legal '
          'normalizations of all five cases: PASS', flush=True)


def a0_model(F, z, w):
    return g.six([a, 0, a*(a+2*c), a,
                  z+w*c+a*(b+c), c*c+F])


def a0_curve(r, k, t):
    delta = 2+r*t
    Delta = delta*delta-t*t
    q = k+t*d
    rho = delta-t*t*b
    tau = 1-r*t*b+a*(1-2*delta/Delta)
    upsilon = a+1-t*t*b*b
    nu = r+t*(b*(tau-1)+2*a/Delta)
    return g.six([
        a*(rho*rho-t*t*(a+1-delta*b)**2)/Delta,
        a*t*(t*c*tau+q*rho),
        a*(a+c*rho+t*q*tau),
        a+t*(c*nu+q*upsilon),
        a*b+c*upsilon+q*nu,
        c*c-q*q]), Delta


def a0_membership():
    F, z, w, r, k, t, y, f = s.symbols('F z w r k t y f')
    unshifted = g.six([a, 0, a*(a+y+2*c), a,
                      z+w*c+a*(b+c), c*c+y*c+f])
    shifted = move(unshifted, [a, b, c+y/2, d+y*c/2+y*y/8],
                   [a, b, c-y/2, d-y*c/2+y*y/8])
    base.zero(shifted-a0_model(f-y*y/4, z-w*y/2, w))
    initial = a0_model(F, z, w)
    base.zero(base.jacobi(initial))
    g.globality(initial, (F, z, w))
    normalized = w*move(initial, [a/w, b/w, c/w, d/(w*w)],
                        [w*a, w*b, w*c, w*w*d])
    base.zero(normalized-a0_model(F/(w*w), z/(w*w), 1))

    # Compact expressions after cancellation of all apparent t poles.
    curve, Delta = a0_curve(r, k, t)
    delta = 2+r*t
    q = k+t*d
    numerator = (Delta*curve).applyfunc(s.cancel)
    for coefficient in numerator:
        s.Poly(coefficient, a, b, c, d, r, k, t)
    assert Delta.subs(t, 0) == 4
    base.zero(curve.subs(t, 0)-a0_model(-k*k, k*r, 1))
    base.zero([s.cancel(x) for x in base.jacobi(curve)])
    g.globality(numerator, (r, k, t))

    # Legal projective transformations from the existing F4 family.
    S = s.Matrix([[delta+t, t, -t*(delta+t)],
                  [delta-t, -t, t*(delta-t)], [0, 1, 0]])
    T = s.Matrix([[k, 1, t], [-k, 1, -t], [1, 0, 0]])
    base.zero([S.det()+2*t*Delta, T.det()+2*t])
    lp = delta+t+t*a-t*(delta+t)*b
    lm = delta-t-t*a+t*(delta-t)*b
    forward = s.Matrix([lm/lp, a/lp, (c-q)/(c+q), 1/(c+q)])
    inverse_jac = s.zeros(4)
    inverse_jac[:2, :2] = lp/Delta*s.Matrix([
        [-a*(delta+t)/2, delta*delta-t*t*(a+1)],
        [(delta+t)*(1-t*b)/(2*t), delta-t*t*b]])
    inverse_jac[2:, 2:] = (c+q)*s.Matrix([
        [s.Rational(1, 2), -c], [-1/(2*t), -q/t]])
    base.zero((forward.jacobian(base.coords)*inverse_jac-s.eye(4)).applyfunc(s.cancel))
    ell, kap, mu, ww = t-r*t-1, r*t+t+1, t-r*t-2, r*t+t+2
    F4 = g.six([a*b, (ell+kap+ww*b*d)*a*c+mu*b*d,
                (kap-1+ww*b*d)*a*d, (kap+1+ww*b*d)*b*c,
                (kap+ww*b*d)*b*d, c*d])
    pulled = inverse_jac*(-2*t*F4.subs(dict(zip(base.coords, forward)),
                                      simultaneous=True))*inverse_jac.T
    base.zero((pulled-curve).applyfunc(s.cancel))

    # T is exactly the old A-main target matrix after d -> d+k/t.
    T0 = s.Matrix([[0, 1, t], [0, 1, -t], [1, 0, 0]])
    translation = s.Matrix([[1, 0, 0], [0, 1, 0], [k/t, 0, 1]])
    base.zero(T-T0*translation)
    print('A0: all-parameter Jacobi/globality, w=1 normalization, '
          'six pole-free coefficients, exact F4 inverse push, '
          'and central fibre (F,z,w)=(-k^2,kr,1): PASS')
    print('The dense open F*w!=0 is covered over C; all exceptional values '
          'follow by closedness as proved in the manuscript.')


def c_model(mu, y, f, rr, z, w):
    return r.model(0, mu, y, f, -1, -y/2, z, w, 0, rr, 1-mu)


def primary_branch():
    mu, y, rr, f, z, w, t = s.symbols('mu y rr f z w t')
    E1 = 2*mu*rr-(1-mu)*y
    E2 = 2*(mu+1)*f-y*(y+rr)
    r.same_span(r.equations(*c_model(mu, y, f, rr, z, w)), [E1, E2])
    base.zero([2*mu*E2+y*E1-(mu+1)*(4*mu*f-y*y)])
    main = c_model(mu, y, y*y/(4*mu), (1-mu)*y/(2*mu), z, w)
    base.zero([s.cancel(q) for q in r.equations(*main)])
    # Every mu=0 point has y=f=0 and arbitrary rr.  This actual path
    # reaches it from the same irreducible rational graph.
    path = r.bivector(c_model(t, 2*t*rr/(1-t), t*rr*rr/(1-t)**2,
                              rr, z, w)).applyfunc(s.cancel)
    base.zero([s.cancel(q) for q in base.jacobi(path)])
    base.zero(path.subs(t, 0)-r.bivector(c_model(0, 0, 0, rr, z, w)))
    # At mu=-1, the additional branch has rr=-y and arbitrary f.
    extra = c_model(-1, y, f, -y, z, w)
    base.zero(r.equations(*extra))
    base.zero([s.cancel(q.subs(mu, -1)) for q in r.bivector(main)
               -r.bivector(c_model(-1, y, -y*y/4, -y, z, w))])
    print('C full equations: irreducible main branch, all mu=0 points, '
          'and the separately retained mu=-1 additional branch: PASS', flush=True)


def projective_coordinates(M, x, y):
    homogeneous = M*s.Matrix([1, x, y])
    return [homogeneous[1]/homogeneous[0], homogeneous[2]/homogeneous[0]]


def c_normalized(mu, chi, W):
    return g.six([a, 0, a*(a+c), a-mu*c,
                  W*c-d+(1-mu)*b*c+a*(b+c), chi+mu*c*c])


def uniform_c_membership():
    mu, y, rr, f, tau, chi, z, w, W, eps = s.symbols(
        'mu y rr f tau chi z w W eps')
    first = 2*mu*rr-(1-mu)*y
    second = 2*(mu+1)*f-y*(y+rr)
    base.zero([y-2*mu*(rr+y/2)+first])
    base.zero([first.subs({y: 2*mu*tau, rr: (1-mu)*tau}, simultaneous=True)])
    base.zero([second.subs({y: 2*mu*tau, rr: (1-mu)*tau}, simultaneous=True)
               -2*(mu+1)*(f-mu*tau*tau)])
    initial = r.bivector(c_model(mu, 2*mu*tau, chi+mu*tau*tau,
                                (1-mu)*tau, z, w))
    shifted = move(initial, [a, b, c+tau, d+tau*c+tau*tau/2],
                   [a, b, c-tau, d-tau*c+tau*tau/2])
    zz = z-w*tau-tau*tau/2
    shifted = move(shifted, [a, b, c, d-zz], [a, b, c, d+zz])
    base.zero(shifted-c_normalized(mu, chi, w+(1-mu)*tau))
    base.zero(base.jacobi(c_normalized(mu, 0, W)))
    base.zero(base.jacobi(c_normalized(-1, chi, W)))

    # Both parameters of the normalized main branch are retained.
    tt, ss, rr = mu-2*W*eps, 1-mu, -1
    phi = g.six([a*b, a*c, tt*a*d+rr*c-ss*rr*b,
                 ss*b*c-c*c, b*d-c*d, (1-ss)*c*d])
    S = s.Matrix([[1, 0, 0], [0, eps, 1], [0, -eps, 1]])
    T = s.Matrix([[1, 0, eps], [0, 1, 0], [1, 0, -eps]])
    base.zero([S.det()-2*eps, T.det()+2*eps])
    forward = s.Matrix(projective_coordinates(S, a, b)
                       +projective_coordinates(T, c, d))
    base.zero(forward-s.Matrix([b+eps*a, b-eps*a,
                               c/(1+eps*d), (1-eps*d)/(1+eps*d)]))
    inverse_jac = forward.jacobian(base.coords).inv()
    curve = (2*eps*inverse_jac
             *phi.subs(dict(zip(base.coords, forward)), simultaneous=True)
             *inverse_jac.T).applyfunc(s.cancel)
    for ij in engine.PAIRS:
        s.Poly(curve[ij], a, b, c, d, mu, W, eps, domain=s.QQ)
    base.zero(base.jacobi(curve))
    g.globality(curve, (mu, W, eps))
    central = g.six([b*b, c*(mu*b+c),
                    -mu*a+(mu-1)*b*d+W*b+c*d,
                    0, -b+c, -mu*c])
    base.zero(curve.subs(eps, 0)-central)
    translated = move(central, [a+1/mu, b, -c, d],
                      [a-1/mu, b, -c, d])
    desired = move(c_normalized(mu, 0, W), [b/a, 1/a, 1/c, d/c],
                   [1/b, a/b, 1/c, d/c])
    base.zero(translated-desired)
    print('C uniform membership: division-free two-branch normalization, '
          'all-parameter B^triangle contraction, polynomial extension, '
          'global Jacobi, and exact central identification: PASS', flush=True)


def exact_bridge():
    e = s.symbols('e')
    S = s.Matrix([[0, 1, 0], [1, -e/3, e], [1, e/3, -e]])
    T = s.Matrix([[0, -1, -e], [1, 0, 0], [0, -1, e]])
    assert S.det() == T.det() == 2*e
    forward = s.Matrix(projective_coordinates(S, a, b)
                       +projective_coordinates(T, c, d))
    ss = -2-2*e
    # Phi_{t,s,r} from eq:product-triangle-borel-family, at (3,ss,-1).
    phi = g.six([a*b, a*c, 3*a*d-c+ss*b,
                 ss*b*c-c*c, b*d-c*d, (1-ss)*c*d])
    inverse_jacobian = forward.jacobian(base.coords).inv()
    bridge = (2*e*inverse_jacobian
              *phi.subs(dict(zip(base.coords, forward)), simultaneous=True)
              *inverse_jacobian.T).applyfunc(s.cancel).applyfunc(s.expand)
    g.globality(bridge, (e,))
    base.zero(base.jacobi(bridge))
    central = r.bivector(c_model(3, 0, 0, 0, 0, 1))
    base.zero(bridge.subs(e, 0)-central)
    base.zero([bridge[0, 1]-a*(1-e*e*(b-a/3)**2),
               bridge[2, 3]-(3+2*e)*(c*c-e*e*d*d)])
    assert max(s.Poly(q, e).degree() for q in bridge if q) == 4
    print('Exact B^triangle bridge: invertible projective matrices for e!=0, '
          'polynomial extension of degree four, full Jacobi/globality, '
          'and central C(mu=3): PASS', flush=True)
    return central


def central_regularity(point_matrix, show=False):
    point = regular.dictionary(point_matrix)
    J = s.Matrix(engine.derivative_matrix(point))
    assert DomainMatrix.from_Matrix(J).convert_to(s.QQ).rank() == 67
    certificate = engine.rank_certificate(r.integer_columns(J))
    assert certificate[0] == 67 and certificate[3] == 48
    if show:
        print('J', certificate, flush=True)
    print('Central point: full 160x84 Jacobi rank 67; with the existing '
          '17-dimensional B^triangle, the full local ring is regular: PASS', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    args = parser.parse_args()
    complete_P_normalization()
    a0_membership()
    primary_branch()
    uniform_c_membership()
    point = exact_bridge()
    central_regularity(point, args.certificates)


if __name__ == '__main__':
    main()
