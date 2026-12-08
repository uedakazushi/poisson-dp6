"""Regular nilpotent P: complete closed-point equations and an open-orbit pair.

2026-12-08 / v0.49. Python 3 + SymPy.  All 34 coefficients of D,C,H,B
are retained before the linear reduction.  The three residual families
are complete closed-point inputs. Component membership is established for
the conic cases, all nonzero-lambda cases, the A main branch and the
displayed double-line/concurrent open orbit. The remaining A0, B and C
families are assigned by highest_membership, highest_cubic and
highest_exceptional, together with the manuscript proofs.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_log_general as g
from check_product_doubleline_highest_structure import flat, pure
from check_product_doubleline_highest_proportional import same_span, span_contains, move
from check_product_triangle_zero_pure_components import integer_columns

base, regular, engine = g.base, g.regular, g.engine
a, b, c, d = base.coords
K, P, L = g.projective(q0=1), g.projective(p0=1, q1=1), s.zeros(3)


def equations(D, C, H, B):
    return (list(x for M in flat(C, D, H, P, K, L) for x in M)
            +base.coeffs(pure(C, D, H, P, K, L, B), (c, d)))


def model(lam, mu, y, f, alpha, x, z, w, h, r, v):
    delta = alpha+2-lam
    gamma = delta-2*mu+h-v
    D = g.projective(p0=-lam, q0=y+x+r, q1=delta)
    H = g.projective(p0=h, q0=r, q1=v)
    C = g.projective(p0=x, p1=gamma, q0=z, q1=w, q2=alpha)
    B = f+y*c+lam*d+mu*c*c
    return D, C, H, B


def bivector(data):
    D, C, H, B = data
    return regular.pi_matrix(a*D+a*a*K, C+b*H+a*P+a*b*K, B)


def complete_reduction():
    f, y, lam, mu, q, omega, alpha, x, z, w, h, r, v, eta = pars = s.symbols(
        'f y lam mu q omega alpha x z w h r v eta')
    delta = alpha+2-lam
    gamma = delta-2*mu+h-v
    D = g.projective(p0=-lam, p1=-q, q0=y+x+r, q1=delta, q2=eta)
    H = g.projective(p0=h, p1=q+eta+3*omega, q0=r, q1=v, q2=eta)
    C = g.projective(p0=x, p1=gamma, p2=-q, p3=q+eta,
                     q0=z, q1=w, q2=alpha)
    B = f+y*c+lam*d+mu*c*c+q*c*d+omega*c**3
    D0, ds = g.generic('D')
    C0, cs = g.generic('C')
    H0, hs = g.generic('H')
    FF = flat(C0, D0, H0, P, K, L)
    QQ = pure(C0, D0, H0, P, K, L, base.B)
    linear = list(FF[1])+list(FF[4])+base.coeffs([QQ[1], QQ[4]], (c, d))
    variables = ds+cs+hs+tuple(base.bs)
    A, rhs = s.linear_eq_to_matrix(linear, variables)
    vector = s.Matrix(g.coefficients(D)+g.coefficients(C)+g.coefficients(H)
        +[s.Poly(B, c, d).coeff_monomial(base.B.diff(t)) for t in base.bs])
    assert A.rank() == 20 and vector.jacobian(pars).rank() == 14
    base.zero(A*vector-rhs)
    raw = equations(D, C, H, B)
    span_contains(raw, [omega*(2*q+eta), omega*(2*q+6*omega+eta), q*(q+eta)])
    reduced = [s.factor(e.subs(omega, 0)) for e in raw]
    E1 = 3*lam*q-3*q*alpha-5*q-eta
    E2 = 3*lam*eta+3*q*alpha+4*q-eta
    span_contains(reduced, [E1, E2])
    base.zero([q*(E1+E2)-(3*lam-2)*q*(q+eta)-q*q])
    # omega^2=q^2=0 force omega=q=0 at closed points; E1 then gives eta=0.
    D, C, H, B = model(lam, mu, y, f, alpha, x, z, w, h, r, v)
    rho = y+x+r
    residual = [h-lam*gamma, lam*v+h*delta,
        alpha*rho-delta*x-lam*w+r, delta*(alpha-gamma)+v,
        lam*(x+r), lam*(delta-2*mu), h*y+lam*r, 2*mu*h+lam*v,
        x*(y+r)+(lam-h)*z-(gamma+alpha)*f,
        x*(2*mu+v)+gamma*r-alpha*y+(lam-h)*w,
        gamma*(mu+v)-alpha*mu, h*(alpha+1)]
    same_span(equations(D, C, H, B), residual)
    print('All 34 variables: affine rank 20 / dimension 14, closed-point high-degree elimination, '
          'and all twelve residual equations: PASS', flush=True)


def conic_and_nonzero_lambda():
    mu, y, f, lam, h, z = s.symbols('mu y f lam h z')
    first = model(2-2*mu, mu, y, f, 0, 0, 0, 0, 0, 0, 0)
    ll = 1-2*mu
    second = model(ll, mu, y, f, -1, -y/2, (y*y/2-f)/ll,
                   -y/2, -ll/2, y/2, mu)
    base.zero(equations(*first))
    base.zero([s.cancel(x) for x in equations(*second)])
    Q = s.Matrix([[f, y/2, lam/2], [y/2, mu, 0], [lam/2, 0, 0]])
    assert s.factor(Q.det()) == -lam*lam*mu/4
    canonical = model(lam, 0, 0, 0, lam-2, 0, z, 0, h, 0, 0)
    same_span(equations(*canonical), [h*(lam-1), (lam-h)*z])
    # The centralizer of K,P removes y and f when lam != 0.
    tt = y/lam
    ss = f/lam-y*y/(2*lam*lam)
    forward = s.Matrix([c+tt, d+tt*c+tt*tt/2+ss])
    jac = forward.jacobian((c, d))
    inv = {c: c-tt, d: d-tt*c+tt*tt/2-ss}
    base.zero((jac*g.field(K)).subs(inv, simultaneous=True)-g.field(K))
    base.zero((jac*g.field(P)).subs(inv, simultaneous=True)-g.field(P))
    base.zero([(lam*d+y*c+f).subs(inv, simultaneous=True)-lam*d])
    print('Nonzero lambda: two conic branches, determinant, centralizer normalization, '
          'and three remaining canonical branches: PASS', flush=True)


def zero_lambda_families():
    delta, mu, v = s.symbols('delta mu v')
    E1 = (delta+1)*v+2*delta*(mu-1)
    E2 = delta*v-2*mu*mu-3*mu*v-v*v+2*mu
    base.zero([s.resultant(E1, E2, v)-2*(delta-1)*(mu-delta*delta)*(mu-1)])
    base.zero([E1.subs({delta: -1, mu: 1}),
               E2.subs({delta: -1, mu: 1})+v*(v+4)])
    alpha, y, r, f, z, w = s.symbols('alpha y r f z w')
    xx = alpha*(y-r)/2
    A = model(0, 1, y, f, alpha, xx, z, w, 0, r, 0)
    same_span(equations(*A), [(2*alpha+1)*r, alpha*(y*y-r*r-4*f)])
    ss = s.symbols('s')
    xx = ((ss-2)*y+(ss-1)*r)/2
    B = model(0, ss*ss, y, -xx*(y+r)/2, ss-2, xx, z, w,
               0, r, -2*ss*(ss-1))
    same_span(equations(*B), [(ss-2)*((ss-1)*y+ss*r)])
    C = model(0, mu, y, f, -1, -y/2, z, w, 0, r, 1-mu)
    same_span(equations(*C), [2*mu*r-(1-mu)*y, 2*(mu+1)*f-y*(y+r)])
    print('Zero lambda: all three base curves, delta=-1 exception, '
          'and complete constant-coefficient relations: PASS', flush=True)


def L_membership():
    lam, h, z = s.symbols('lam h z')
    pi = g.six([a, -lam*a, a*a, a+h*(b+c),
                z+(lam-2)*d+a*(b+c), lam*d])
    transformed = -move(pi, [d, c, a, b], [c, d, b, a])/lam
    expected = g.six([a, c*c/lam, (z+(lam-2)*a+c*(d+b))/lam,
                      -c, (c+h*(d+b))/lam, -c/lam])
    base.zero(transformed-expected)
    N = s.Matrix([[0, -1, 0], [0, 0, 0], [z, b, 0]])
    boundary = s.Matrix([transformed[0, 2], transformed[0, 3]]).subs(a, 0)
    base.zero(boundary-g.field(N)/lam)
    E21 = s.zeros(3)
    E21[2, 1] = 1
    base.zero(N*N+z*E21)
    base.zero(N**3)
    # z != 0 gives regular nilpotence.  When z=0 this exact constant
    # target conjugation gives the independent common-kernel boundary.
    S = s.Matrix([[0, 1, 0], [-lam, 0, 0], [0, 0, lam]])
    E10, E20 = s.zeros(3), s.zeros(3)
    E10[1, 0], E20[2, 0] = 1, 1
    base.zero([S.det()-lam*lam])
    base.zero(S*N.subs(z, 0)*S.inv()/lam-E10-b*E20)
    print('All L branches: six transformed coefficients, regular nilpotence for z!=0, '
          'and exact common-kernel conjugation for z=0: PASS', flush=True)


def open_orbit_family():
    y, r, z, w = s.symbols('y r z w')
    return bivector(model(0, 1, y, (y*y-r*r)/4, -s.Rational(1, 2),
        (r-y)/4, z, w, 0, r, 0)), (y, r, z, w)


def A_main_membership():
    alpha, t, y, z, w = s.symbols('alpha t y z w')
    central = g.six([a, 0, a*(a+(alpha+2)*c), a+alpha*c,
                     c+alpha*d+a*(b+c), c*c])
    initial = bivector(model(0, 1, y, y*y/4, alpha, alpha*y/2,
                              z, w, 0, 0, 0))
    shifted = move(initial, [a, b, c+y/2, d+y*c/2+y*y/8],
                   [a, b, c-y/2, d-y*c/2+y*y/8])
    zz = z-w*y/2+alpha*y*y/8
    shifted = move(shifted, [a, b, c, d+zz/alpha],
                   [a, b, c, d-zz/alpha])
    normalized = w*move(shifted, [a/w, b/w, c/w, d/(w*w)],
                          [a*w, b*w, c*w, d*w*w])
    base.zero(normalized-central)
    delta = alpha+2
    lp = delta+t+t*a-t*(delta+t)*b
    lm = delta-t-t*a+t*(delta-t)*b
    forward = s.Matrix([lm/lp, a/lp, (c-t*d)/(c+t*d), 1/(c+t*d)])
    ell, kap, mm, ww = t-alpha-1, alpha+t+1, t-alpha-2, alpha+t+2
    F4 = g.six([a*b, (ell+kap+ww*b*d)*a*c+mm*b*d,
        (kap-1+ww*b*d)*a*d, (kap+1+ww*b*d)*b*c,
        (kap+ww*b*d)*b*d, c*d])
    inverse_jac = forward.jacobian(base.coords).inv()
    curve = (inverse_jac*(-2*t*F4.subs(dict(zip(base.coords, forward)),
        simultaneous=True))*inverse_jac.T).applyfunc(s.factor)
    base.zero([s.cancel(q) for q in base.jacobi(curve)])
    base.zero(curve.subs(t, 0)-central)
    g.globality(((delta*delta-t*t)*curve).applyfunc(s.cancel), (alpha, t))
    print('A main branch: legal normalization and exact F4 projective degeneration '
          'with regular central fibre: PASS', flush=True)


def open_orbit_component(show=False):
    pi, parameters = open_orbit_family()
    y, r, z, w = parameters
    base.zero(base.jacobi(pi))
    g.globality(pi, parameters)
    pf = s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])
    assert pf.coeff(a, 3) == 1
    base.zero([pi[2, 3]-(c+(y-r)/2)*(c+(y+r)/2)])
    rule = {y: 0, r: 1, z: 0, w: 1}
    point = regular.dictionary(pi.subs(rule))
    J = s.Matrix(engine.derivative_matrix(point))
    G = s.Matrix(engine.parameter_matrix(point, []))
    D = s.Matrix(engine.parameter_matrix(point, [point]))
    assert J*D == s.zeros(160, 17)
    for name, matrix, wanted_rank, wanted_minor in [
            ('J', J, 68, 31), ('G', G, 15, 52), ('G+scale', D, 16, 13)]:
        assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == wanted_rank
        certificate = engine.rank_certificate(integer_columns(matrix))
        assert certificate[0] == wanted_rank and certificate[3] == wanted_minor
        if show:
            print(name, certificate, flush=True)
    mixed = s.Matrix(8, 8, engine.coordinates(point)[10:74])
    assert mixed.rank() == 4
    # Universal target support <d_d,c*d_d,P,C> bounds mixed rank by four.
    Dm, Cm, Hm, BB = model(0, 1, y, (y*y-r*r)/4, -s.Rational(1, 2),
        (r-y)/4, z, w, 0, r, 0)
    base.zero(Dm-((3*y+5*r)/4)*K-s.Rational(3, 2)*g.projective(q1=1))
    base.zero(Hm-r*K)
    permutation = (2, 3, 0, 1)
    swapped = pi.subs({a: c, b: d, c: a, d: b}, simultaneous=True).extract(permutation, permutation)
    base.zero(base.jacobi(swapped))
    g.globality(swapped, parameters)
    print('Open-orbit pair: universal Poisson/globality, rank four, mixed four, '
          'J68 / G15 / G+scale16 with minors31/52/13, and factor exchange: PASS', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    args = parser.parse_args()
    complete_reduction()
    conic_and_nonzero_lambda()
    L_membership()
    zero_lambda_families()
    A_main_membership()
    open_orbit_component(args.certificates)


if __name__ == '__main__':
    main()
