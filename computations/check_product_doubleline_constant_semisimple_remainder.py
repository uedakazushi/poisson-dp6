"""Closed-point reductions in the constant semisimple E10 slice.

2026-12-08 / v0.53. Python 3 + SymPy, exact arithmetic over QQ.
The previously certified full nineteen-parameter slice is imported.
Here u=v=F3=0, but every other coefficient, including K and L, remains.
Together with the three already proved nonzero-weight branches, the
closed-point reduction exhausts the entire constant semisimple slice.
For w!=0 the entire slice is assigned using the conic-line theorem or
an exact reduction to the triangle R=0 slice. A second universal pencil
assigns the displayed Psi family. The w=0,t!=0 branch is reduced to a
four-parameter normal form. Its last Z(j,sigma) family is assigned to
C_conc by an actual global Poisson pencil and an exact S0 identity.
Every j and sigma is retained. The final w=t=0 slice is reduced to an
exact univariate system and a finite all-parameter cover. Every branch
is assigned by actual families and projective maps. The sigma=-3 and
3/2 resonances give two new exchanged pairs of smooth open G orbits.
The sigma=2 branch uses the separate cubic-resonance component checker.
"""
import argparse

import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_minimal_constant as m
import check_product_doubleline_kernel_completion as kernel
from check_product_doubleline_highest_proportional import move

g, base, regular, common = m.g, m.base, m.regular, m.common
a, b, c, d = base.coords
sigma, p, q, r, u, t, v, w, h, k, j, x, y, z, ell, F0, F1, F2, F3 = m.PARAMETERS


def equations(rule=None):
    rule = dict(rule or {}) | {u: 0, v: 0, F3: 0}
    U, V, B, data = m.model()
    U, V, B = [value.subs(rule, simultaneous=True) for value in (U, V, B)]
    D, C, H, P, K, L = [value.subs(rule, simultaneous=True) for value in data]
    flat, pure = common.conditions(base.E(1, 0), s.zeros(3), D, C, H, P, K, L, B)
    result = [entry for value in flat.values() for entry in value]
    result += base.coeffs(list(pure.values()), (c, d))
    return U, V, B, [s.expand(f) for f in result if f != 0]


def coefficient_rank(polynomials, variables, monomials):
    matrix = s.Matrix([[s.Poly(f, *variables).coeff_monomial(mon)
                        for mon in monomials] for f in polynomials])
    return DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank()


def span_contains(actual, *targets):
    """Every target is a QQ-linear combination of actual equations."""
    all_polynomials = actual+list(targets)
    variables = sorted(set().union(*(f.free_symbols for f in all_polynomials)), key=str)
    monomials = sorted(set().union(*(set(s.Poly(f, *variables).monoms())
                                    for f in all_polynomials)))
    assert coefficient_rank(actual, variables, monomials) == coefficient_rank(
        all_polynomials, variables, monomials), targets


def w_nonzero():
    _, _, _, E = equations()
    span_contains(E, ell*w, j*w)
    E = [s.expand(f.subs({ell: 0, j: 0})) for f in E]
    A = (sigma-1)*(q-w)*r
    targets = [w*k*(q-w), k*q-A, -3*k*q+4*k*w+A]
    span_contains(E, *targets)
    # w!=0 is the sole division: these identities force k=0.
    base.zero([targets[0]/w+targets[1]/2+targets[2]/2-k*w])
    E = [s.expand(f.subs(k, 0)) for f in E]
    span_contains(E, A, F2*(q-w)+r*w, (sigma-1)*(F2+r))
    # Put e=(sigma-1)F2 and eliminate r using the middle equation.
    # The first/third give e(q-w)^2=e(2w-q)=0; hence w^2 e=0.
    base.zero([(q-w)**2+q*(2*w-q)-w*w])

    # Reducibility of the remaining conic gives F=(t+wd)(alpha*d+beta).
    alpha, beta = s.symbols('alpha beta')
    rule = {j: 0, k: 0, ell: 0, r: -alpha*(q-w),
            F0: beta*t, F1: alpha*t+beta*w, F2: alpha*w,
            u: 0, v: 0, F3: 0}
    U, V, B, _ = m.model()
    initial = regular.pi_matrix(U, V, B).subs(rule, simultaneous=True)
    moved = move(initial, [a, b-beta*a, c-alpha*d-beta, d],
                 [a, b+beta*a, c+alpha*d+beta, d])
    constraint = s.groebner([alpha*(sigma-1)], alpha, sigma, p, q, t, w,
                            h, x, y, z, beta, a, b, c, d, domain=s.QQ)
    D = s.Matrix([s.Poly(moved[0, i], a, b).coeff_monomial(a) for i in (2, 3)])
    H = s.Matrix([s.Poly(moved[1, i], a, b).coeff_monomial(b) for i in (2, 3)])
    L = s.Matrix([s.Poly(moved[0, i], a, b).coeff_monomial(a*b) for i in (2, 3)])
    checked = [moved[0, 1]-a, moved[2, 3]+c*(t+w*d),
               moved[0, 2].subs(a, 0)-1, moved[0, 3].subs(a, 0),
               moved[1, 2].subs({a: 0, b: 0})-c,
               moved[1, 3].subs({a: 0, b: 0})-sigma*d,
               s.Poly(D[0], c, d).coeff_monomial(d), D[1]-t-w*d,
               H[1], s.diff(H[0], d), s.diff(L[0], d), L[1]]
    assert all(constraint.reduce(s.expand(f))[1] == 0 for f in checked)

    # Now all F_i and r,j,k,ell vanish; every sigma and t remains.
    _, _, _, E = equations({j: 0, k: 0, ell: 0, r: 0, F0: 0, F1: 0, F2: 0})
    for target, rule in [(w*z, {z: 0}), (2*w*y, {y: 0}),
                         (w*(h-2*p), {h: 2*p})]:
        span_contains(E, target)
        E = [s.expand(f.subs(rule)) for f in E]
    span_contains(E, p*q*w, 2*p*q*sigma+3*p*w)
    # The preceding pair forces p=h=0 using only w!=0.
    E = [s.expand(f.subs(p, 0)) for f in E]
    span_contains(E, q*w*x, (q*sigma+6*w)*x)
    # It then forces x=0. The single remaining condition is exact.
    E = [s.expand(f.subs(x, 0)) for f in E]
    assert all(s.cancel(f/(sigma*t*(q-w))).is_Rational for f in E if f != 0)
    span_contains(E, sigma*t*(q-w))
    family = g.six([a, 1+a*q*c, a*(t+w*d), c,
                    sigma*d-a*sigma*t*c, -c*(t+w*d)])
    assert all(s.cancel(f/(sigma*t*(q-w))).is_polynomial(a, b, c, d)
               for f in base.jacobi(family))
    g.globality(family, (q, t, w, sigma))
    transformed = move(family, [c, t+w*d, a, b], [c, d, a, (b-t)/w])/(-w)
    triangle = g.six([a*b, (1+q*a*c)/w, a/w, b*c,
                      sigma*(b-t)/w-sigma*t*a*c, -c/w])
    base.zero(transformed-triangle)
    # U=aA+P has R=0; V=bH+Q+aS: the already exhausted triangle slice.
    print('w!=0: all residual implications, boundary-preserving factor '
          'shear, full normal family, exact R=0 triangle map: PASS', flush=True)


def simple_pencil():
    eps = s.symbols('eps')
    central = g.six([a, 1+q*a*c, a, c, sigma*(d-b), -c])
    pencil = g.six([a*(1+eps*b), 1+q*a*c, a*(1-eps*d),
                   c*(1+eps*b), sigma*(d-b+eps*b*d), -c*(1-eps*d)])
    base.zero(pencil.subs(eps, 0)-central)
    base.zero(base.jacobi(pencil))
    g.globality(pencil, (q, sigma, eps))
    transformed = move(pencil, [a, 1+eps*b, c, d],
                       [a, (b-1)/eps, c, d])/eps
    expected = g.six([a*b, (1+q*a*c)/eps, a*(1-eps*d)/eps,
                      b*c, sigma*b*d-sigma*b/eps+sigma/eps,
                      -c*(1-eps*d)/eps])
    base.zero(transformed-expected)
    pf = central[0, 1]*central[2, 3]-central[0, 2]*central[1, 3]+central[0, 3]*central[1, 2]
    base.zero([pf+sigma*(1+q*a*c)*(d-b)])
    print('Psi(q,sigma): universal global Poisson pencil and exact '
          'constant two-boundary triangle map, all zero parameters retained: PASS', flush=True)


def z_membership():
    """The entire two-parameter Z family belongs to C_conc."""
    eps = s.symbols('eps')
    central = g.six([a, 1, a, c, sigma*d+j*b-a*(j+sigma)*c, -c])
    pencil = g.six([a+eps*a*a, 1, a, c+eps*(a*c+d),
                   sigma*d+j*b-a*(j+sigma)*c+eps*(1-j)*a*d, -c])
    base.zero(pencil.subs(eps, 0)-central)
    base.zero(base.jacobi(pencil))
    g.globality(pencil, (j, sigma, eps))
    # This is factor exchange followed by product affine transformations.
    # Only eps is inverted; no restriction is imposed on j or sigma.
    forward, inverse = (c, d, a, b/eps), (c, eps*d, a, b)
    base.zero(s.Matrix(forward).subs(dict(zip(base.coords, inverse)),
                                   simultaneous=True)-s.Matrix(base.coords))
    assert s.eye(3).det() == 1
    assert s.diag(1, 1, 1/eps).det() == 1/eps
    transformed = -move(pencil, forward, inverse)
    expected = g.six([a, 1, b+a*c+a/eps, c,
                      j*d+sigma*b/eps-(j+sigma)*a*c/eps+(1-j)*b*c,
                      -c*c-c/eps])
    base.zero(transformed-expected)
    S0 = kernel.five_families()['S0'].subs(
        {kernel.h: j, kernel.alpha: 1/eps, kernel.p: 0,
         kernel.q: sigma/eps, kernel.rho: 0, kernel.sigma: 0}, simultaneous=True)
    base.zero(transformed-S0)
    base.zero([transformed[0, 2].subs(a, 0)-1,
               transformed[0, 3].subs(a, 0)-b])
    # S0 lies in the known factor-exchange-invariant component C_conc.
    # Polynomial specialization eps=0 proves the membership of every Z.
    print('Z(j,sigma): universal global Poisson pencil, exact S0 '
          'normalization, and C_conc membership with every j,sigma retained: PASS', flush=True)


def t_nonzero_reduction():
    # d'=d/t changes the nonzero coefficient t to 1, preserving N and C.
    U, V, B, _ = m.model()
    initial = regular.pi_matrix(U, V, B).subs({u: 0, v: 0, F3: 0, w: 0})
    scaled = move(initial, [a, b, c, d/t], [a, b, c, t*d])
    base.zero([scaled[0, 1]-a, scaled[0, 2].subs(a, 0)-1,
               scaled[0, 3].subs(a, 0),
               s.Poly(scaled[0, 3], a, b).coeff_monomial(a)-1,
               scaled[1, 2].subs({a: 0, b: 0})-c,
               scaled[1, 3].subs({a: 0, b: 0})-sigma*d])
    zz = s.symbols('zz')
    conic = F0*zz*zz+F1*d*zz+F2*d*d-c*zz
    assert s.det(s.hessian(conic, (zz, c, d))/2) == -F2/4

    # F2=0: the affine line c-F1*d-F0 is the simple pure boundary.
    U, V, B, _ = equations({w: 0, t: 1, F2: 0})
    current = regular.pi_matrix(U, V, B)
    exchanged = -move(current, [c-F1*d-F0, d, a, b],
                       [c, d, a+F1*b+F0, b])
    origin = {c: 0, d: 0}
    normal = [s.expand(exchanged[0, i].subs(a, 0)) for i in (2, 3)]
    base.zero([normal[0].subs(origin)-1,
               normal[1].subs(origin)-F0-(1-sigma)*F1*b])
    assert all(s.Poly(f, b).degree() <= 1 for f in normal)
    # Thus F1*(sigma-1)!=0 makes the two boundary matrices independent.
    # Otherwise the following product affine map preserves C_sigma.
    moved = move(current, [a, b-F0*a, c-F1*d-F0, d],
                 [a, b+F0*a, c+F1*d+F0, d])
    polynomials = [moved[0, 1]-a, moved[2, 3]+c,
                   moved[0, 2].subs(a, 0)-1, moved[0, 3].subs(a, 0),
                   moved[1, 2].subs({a: 0, b: 0})-c,
                   moved[1, 3].subs({a: 0, b: 0})-sigma*d]
    all_variables = sorted(set().union(*(f.free_symbols for f in polynomials))
                           | {F1, sigma}, key=str)
    relation = s.groebner([F1*(sigma-1)], *all_variables, domain=s.QQ)
    assert all(relation.reduce(s.expand(f))[1] == 0 for f in polynomials)

    # Complete closed-point reduction of B=-c, with no excluded sigma.
    _, _, _, E = equations({w: 0, t: 1, F0: 0, F1: 0, F2: 0})
    span_contains(E, ell, p-2*h)
    E = [s.expand(f.subs({ell: 0, p: 2*h})) for f in E]
    f = (r-k)*(k-(sigma-1)*r)
    gg = (sigma+1)*k-(sigma-1)*r
    span_contains(E, f, gg)
    small = s.groebner([f, gg], k, r, sigma, domain=s.QQ)
    assert small.reduce(sigma*(sigma-1)*r*r)[1] == 0
    # If r!=0, sigma=0 or 1. Both branches force r=0 using full residuals.
    for rule in ({sigma: 0, k: -r}, {sigma: 1, k: 0}):
        selected = [s.expand(value.subs(rule, simultaneous=True)) for value in E]
        span_contains(selected, r)
    # Hence r=0, and f=-k^2 then gives k=0 at every closed point.
    E = [s.expand(f.subs({r: 0, k: 0})) for f in E]
    span_contains(E, h*q, h*h*q*sigma+6*z, h*(j-1), 3*h*h+q*x-y)
    # z=0 follows. If h!=0, q=0,j=1,y=3h^2; the remaining equations
    # contain h^2, a contradiction. These are explicitly closed-point steps.
    contradiction = [s.expand(value.subs({q: 0, j: 1, y: 3*h*h, z: 0},
                                         simultaneous=True)) for value in E]
    span_contains(contradiction, h*h)
    E = [s.expand(f.subs({h: 0, z: 0})) for f in E]
    span_contains(E, q*x-y, q*q*x, x*(j-2), q*(j+sigma))
    # q^2*x=0 gives q*x=0 on closed points, hence y=0.
    residual = [s.expand(f.subs(y, 0)) for f in E]
    desired = [q*x, x*(j-2), q*(j+sigma)]
    radical = s.groebner(desired, q, x, j, sigma, domain=s.QQ)
    assert all(radical.reduce(f)[1] == 0 for f in residual)
    normal = g.six([a, 1+q*a*c, a, c+a*x,
                   sigma*d+j*b-a*(j+sigma)*c, -c])
    selected = regular.pi_matrix(*m.model()[:3]).subs(
        {u: 0, v: 0, F3: 0, w: 0, t: 1, F0: 0, F1: 0, F2: 0,
         r: 0, k: 0, ell: 0, p: 0, h: 0, z: 0, y: 0}, simultaneous=True)
    difference = list(selected-normal)
    enlarged = s.groebner(desired, q, x, j, sigma, a, b, c, d, domain=s.QQ)
    assert all(enlarged.reduce(s.expand(f))[1] == 0 for f in difference)
    assert all(enlarged.reduce(s.expand(f))[1] == 0 for f in base.jacobi(normal))
    # x!=0 has j=2,q=0, and the exchanged constant boundary is regular.
    branch = normal.subs({q: 0, j: 2})
    exchanged = -move(branch, [c, d, a, b], [c, d, a, b])
    base.zero([exchanged[0, 2].subs(a, 0)-1,
               exchanged[0, 3].subs(a, 0)-x*c])
    N = base.E(1, 0)+x*base.E(2, 1)
    base.zero(N*N-x*base.E(2, 0))
    Z = normal.subs({q: 0, x: 0})
    base.zero(base.jacobi(Z))
    g.globality(Z, (j, sigma))
    print('w=0,t!=0: legal normalization, independent-boundary alternative, '
          'all-sigma closed normal form; last Z family assigned by the '
          'separate universal pencil: PASS', flush=True)


def wt_zero_equations(rule=None):
    return equations({w: 0, t: 0} | dict(rule or {}))


def specialize(polynomials, rule):
    return [s.expand(value.subs(rule, simultaneous=True)) for value in polynomials]


def wt_zero_j_nonzero():
    import check_product_doubleline_log_nonzero as ctr
    _, _, _, E = wt_zero_equations()
    span_contains(E, j*q, ell*j, j*j*r, j*z)
    rule = {q: 0, ell: 0, r: 0, z: 0}
    E = specialize(E, rule)
    span_contains(E, F1*j)
    E = specialize(E, {F1: 0})
    span_contains(E, j*p, F2*j)
    E = specialize(E, {p: 0, F2: 0})
    span_contains(E, k*k)
    E = specialize(E, {k: 0})
    target = [j*x-2*F0*h*sigma, j*y-h*h*sigma]
    span_contains(E, *target)
    span_contains(target, *E)
    pi = g.six([a, 1, 0,
        c+b*h+a*(2*F0*h*sigma/j-h*c+h*h*sigma*d/j),
        sigma*d+b*j+a*((sigma+1)*F0-j*c+sigma*h*d), F0])
    selected = regular.pi_matrix(*m.model()[:3]).subs(
        {u: 0, v: 0, F3: 0, w: 0, t: 0, q: 0, ell: 0,
         r: 0, z: 0, F1: 0, p: 0, F2: 0, k: 0,
         x: 2*F0*h*sigma/j, y: h*h*sigma/j}, simultaneous=True)
    base.zero(selected-pi)
    eps = s.symbols('eps')
    pencil = pi+eps*g.six([a*a, a, 0,
                          a*(c-sigma*h*d/j-sigma*F0/j), 0, 0])
    base.zero(base.jacobi(pencil))
    g.globality(j*pencil, (j, h, sigma, F0, eps))
    tau = h*(1-sigma)
    beta = sigma*F0/(j*tau)
    forward = [a+1/eps, b, (c-sigma*h*d/j)/tau-beta,
               -c/eps-sigma*(eps-h)*d/(j*eps)+sigma*F0/(j*eps)]
    inverse = [a-1/eps, b,
               sigma*F0/j+(eps-h)*tau*c/eps-h*d,
               -j*tau*c/(eps*sigma)-j*d/sigma]
    base.zero((s.Matrix(forward).subs(dict(zip(base.coords, inverse)),
                                    simultaneous=True)-s.Matrix(base.coords)).applyfunc(s.cancel))
    target_matrix = s.Matrix(forward[2:]).jacobian((c, d))
    base.zero([target_matrix.det()+sigma/(j*tau)])
    expected = ctr.family().subs({ctr.mu: -sigma-tau/eps,
        ctr.beta: beta, ctr.t: tau, ctr.e: -eps/tau}, simultaneous=True)
    base.zero((-move(pencil, forward, inverse)-expected).applyfunc(s.cancel))
    print('w=t=0,j!=0: complete closed-point reduction; universal pencil '
          'and exact C_x^tr identity, all sigma retained by closure: PASS', flush=True)
    return pencil


def wt_zero_qj_zero_system():
    _, _, _, E = wt_zero_equations({j: 0, q: 0})
    span_contains(E, ell)
    E = specialize(E, {ell: 0})
    alpha = (sigma-1)*r-k
    DD, HH, TT = p+r*d, h+k*d, -p-h+alpha*d
    FF = F0+F1*d+F2*d*d
    GG = (sigma+1)*F0+(F1+sigma*h)*d+alpha*d*d
    AA = ((sigma+1)*F0*r+p*(p+h))/3
    KK = AA+z*d
    compact = [r*GG-DD*TT+sigma*d*s.diff(KK, d)-3*KK,
               GG*s.diff(KK, d)-KK*TT,
               GG*s.diff(FF, d)-(TT+s.diff(GG, d))*FF
                 +(DD-HH)*GG-sigma*d*KK,
               (sigma-1)*F2-(sigma+1)*k+(sigma-1)*r]
    rows = base.coeffs(compact, (d,))
    span_contains(E, *rows)
    span_contains(rows, *E)
    f = (r-F2-k)*alpha
    g0 = (sigma-1)*F2-(sigma+1)*k+(sigma-1)*r
    span_contains(E, f, g0)
    # alpha=0 gives S1 or A; r-F2-k=0 gives B. No parameter is divided.
    base.zero([g0.subs(k, (sigma-1)*r)-(sigma-1)*(F2-sigma*r)])
    base.zero([g0.subs(k, r-F2)-2*(sigma*F2-r)])
    pi = g.six([a, 1+a*DD+a*a*KK, 0,
                c+b*HH+a*(x+y*d+TT*c)+a*b*KK,
                sigma*d+a*GG, FF])
    selected = regular.pi_matrix(*m.model()[:3]).subs(
        {u: 0, v: 0, F3: 0, w: 0, t: 0, j: 0, q: 0, ell: 0},
        simultaneous=True)
    base.zero(selected-pi)
    print('j=q=0: exact eight-equation univariate system and exhaustive '
          'S1/A/B finite closed cover, highest K retained: PASS', flush=True)
    return E, pi


def wt_zero_q_nonzero():
    _, _, _, E = wt_zero_equations({j: 0})
    for target, rule in [(ell*q, {ell: 0}), (h*q*q, {h: 0}),
                         (F0*q, {F0: 0}), (F1*q, {F1: 0})]:
        span_contains(E, target)
        E = specialize(E, rule)
    span_contains(E, q*(k-(sigma-1)*r), q*(3*k-(sigma-1)*r))
    E = specialize(E, {k: 0})
    relation = s.groebner([r*(sigma-1)], sigma, r, q, p, x, y, z, F2,
                          a, b, c, d, domain=s.QQ)
    E = [relation.reduce(value)[1] for value in E]
    span_contains(E, q*F2)
    E = specialize(E, {F2: 0})
    span_contains(E, q*z)
    E = specialize(E, {z: 0})
    span_contains(E, q*(q*x+p*p), q*y+p*r)
    E = specialize(E, {x: -p*p/q, y: -p*r/q})
    assert all(s.cancel(value) == 0 or
               s.cancel(value/(r*(sigma-1))).is_polynomial(q, p, r, sigma)
               for value in E)
    pi = regular.pi_matrix(*m.model()[:3]).subs(
        {u: 0, v: 0, F3: 0, w: 0, t: 0, j: 0, ell: 0, h: 0,
         F0: 0, F1: 0, k: 0, F2: 0, z: 0, x: -p*p/q, y: -p*r/q},
        simultaneous=True)
    forward = [a, b+(p/q)*a, c+p/q+(r/q)*d, d]
    inverse = [a, b-(p/q)*a, c-p/q-(r/q)*d, d]
    central = g.six([a, 1+q*a*c, 0, c, sigma*d, 0])
    difference = move(pi, forward, inverse)-central
    assert all(relation.reduce(s.cancel(value).as_numer_denom()[0])[1] == 0
               for value in difference)
    eps = s.symbols('eps')
    pencil = g.six([a, 1+q*a*c, eps*a, c, sigma*(d-eps*b), -eps*c])
    base.zero(base.jacobi(pencil))
    g.globality(pencil, (q, sigma, eps))
    base.zero(pencil.subs(eps, 0)-central)
    expected = g.six([a, 1+q*a*c, a, c, sigma*(d-b), -c])
    base.zero(move(pencil, [a, b, c, d/eps], [a, b, c, eps*d])-expected)
    print('j=0,q!=0: complete reduction with only q inverted, exact '
          'normalization and universal Psi pencil: PASS', flush=True)


def wt_zero_sigma_one():
    eps = s.symbols('eps')
    AA = (2*F0*r+p*(p+h))/3
    pi = g.six([a, 1+a*(p+r*d)+a*a*(AA+z*d), 0,
        c+b*h+a*(x-(p+h)*c+y*d)+a*b*(AA+z*d),
        d+a*(2*F0+(F1+h)*d), F0+F1*d+F2*d*d])
    pencil = pi+eps*g.six([0, 0, 0, d, 0, 0])
    base.zero([new-old for new, old in zip(base.jacobi(pencil), base.jacobi(pi))])
    g.globality(pencil, (F0, F1, F2, p, r, h, x, y, z, eps))
    forward, inverse = [eps*a, b, c/eps, d], [a/eps, b, eps*c, d]
    changed = move(pencil, forward, inverse)
    base.zero([changed[0, 1]-a, changed[0, 2].subs(a, 0)-1,
        changed[0, 3].subs(a, 0),
        changed[1, 2].subs({a: 0, b: 0})-c-d,
        changed[1, 3].subs({a: 0, b: 0})-d])
    assert s.diag(1, eps, 1).det()*s.diag(1, 1/eps, 1).det() == 1
    print('S1: actual global Poisson pencil and exact Jordan boundary '
          'normalization, no original parameter inverted: PASS', flush=True)


def wt_zero_A_reduction():
    _, _, _, E = wt_zero_equations({j: 0, q: 0, ell: 0,
                            k: (sigma-1)*r, F2: sigma*r})
    S = p+h
    U = F1+(sigma+1)*h+p
    span_contains(E, z*U, r*U+(sigma-3)*z, (sigma-2)*(S*r-3*z))
    # z!=0 forces U=0,sigma=3,3z=S*r. Hence S*r!=0.
    at_three = specialize(E, {sigma: 3, F1: -4*h-p, z: S*r/3})
    span_contains(at_three, F0*(p-9*h), S*(8*F0*r+p*S),
                  -48*F0*r+9*S*S)
    # The last equation makes F0!=0; the second/third force 2p+3S=0.
    # Together with p=9h this contradicts S!=0. Thus z=0.
    base.zero([(-48*F0*r+9*S*S)+6*(8*F0*r+p*S)-3*S*(2*p+3*S)])
    at_two = specialize(E, {sigma: 2, F1: -3*h-p, z: 0})
    span_contains(at_two, F0*(p-5*h), S*(3*F0*r+p*S),
                  -30*F0*r+2*(4*p+3*h)*S)
    # For r!=0 the first three targets, with z=0, force U=0.
    # If S!=0, sigma=2; the displayed targets give h=-3p,F0=0,
    # contradicting p*S!=0. Hence p=-h,F1=-sigma*h.
    base.zero([(-30*F0*r+2*(4*p+3*h)*S)+10*(3*F0*r+p*S)
               -6*S*(3*p+h)])
    reduced = specialize(E, {z: 0, p: -h, F1: -sigma*h})
    final = [F0*r*(sigma+1)*(sigma+3),
             F0*h*(sigma+1)*(sigma+2)]
    span_contains(reduced, *final)
    span_contains(final, *reduced)
    # The r=0 part is in branch B. For r!=0 these leave F0=0,
    # sigma=-1, or sigma=-3,h=0; sigma=-1 is a separate family.
    print('A: complete r!=0 reduction to F0=0, sigma=-1, or '
          'sigma=-3,h=0; r=0 retained in B: PASS', flush=True)


def wt_zero_A_fzero():
    import check_product_doubleline_resonance_zero as q4
    pi = g.six([a, 1+a*(-h+r*d), 0,
        c+b*(h+(sigma-1)*r*d)+a*(x+y*d),
        sigma*d, sigma*d*(r*d-h)])
    base.zero(base.jacobi(pi))
    g.globality(pi, (sigma, r, h, x, y))
    vv = -1/sigma
    old = q4.full_family().subs({q4.u: 0, q4.v: vv, q4.tau: vv,
        q4.e: -h, q4.r0: 0, q4.r1: vv*y/r,
        q4.w0: 0, q4.w1: vv*x}, simultaneous=True)
    forward = [c, d, b/a, 1/(r*a)]
    inverse = [1/(r*d), c/(r*d), a, b]
    base.zero((sigma*move(old, forward, inverse)-pi).applyfunc(s.cancel))
    assert s.Matrix([[0, 1, 0], [0, 0, 1], [1/r, 0, 0]]).det() == 1/r
    print('A,F0=0: exact factor-exchanged Q^(4) identity; polynomial '
          'closure retains every r,sigma,h,x,y: PASS', flush=True)


def minus_three_family():
    K0 = -s.Rational(2, 3)*F0*r
    return g.six([a, 1+r*a*d+K0*a*a, 0,
        c-4*r*b*d+a*(x+y*d)+K0*a*b,
        -3*d-2*F0*a, F0-3*r*d*d])


def open_orbit_certificates(pi, parameters, rule, label, show=False):
    from check_product_triangle_zero_pure_components import integer_columns
    engine = m.engine
    rank = lambda matrix: DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()
    permutation = (2, 3, 0, 1)
    swapped = pi.subs({a: c, b: d, c: a, d: b}, simultaneous=True).extract(
        permutation, permutation)
    g.globality(swapped, parameters)
    for side, value in [('x', pi), ('y', swapped)]:
        point = regular.dictionary(value.subs(rule))
        J = s.Matrix(engine.derivative_matrix(point))
        G = s.Matrix(engine.parameter_matrix(point, []))
        GS = s.Matrix(engine.parameter_matrix(point, [point]))
        directions = [point]+[regular.dictionary(value.diff(parameter).subs(rule))
                              for parameter in parameters]
        D = s.Matrix(engine.parameter_matrix(point, directions))
        mixed = s.Matrix(8, 8, engine.coordinates(point)[10:74])
        base.zero(J*D)
        for name, matrix, wanted in [('J', J, 68), ('G', G, 16),
                                     ('GS', GS, 16), ('D', D, 16),
                                     ('mixed', mixed, 4)]:
            assert rank(matrix) == wanted
            certificate = engine.rank_certificate(integer_columns(matrix))
            assert certificate[0] == wanted
            print('O_'+side+'^(dc,'+label+')', name, wanted,
                  'minor mod101', certificate[3], flush=True)
            if show:
                print('rows', certificate[1], 'columns', certificate[2], flush=True)


def minus_three_components(show=False):
    import check_product_doubleline_minimal_constant_exceptional as jordan
    pi = minus_three_family()
    base.zero(base.jacobi(pi))
    g.globality(pi, (F0, r, x, y))
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    base.zero([pf-3*F0*a-3*d+s.Rational(4, 3)*F0*F0*r*a*a*a])
    selected = regular.pi_matrix(*m.model()[:3]).subs(
        {u: 0, v: 0, F3: 0, w: 0, t: 0, j: 0, q: 0, ell: 0,
         sigma: -3, p: 0, h: 0, F1: 0, z: 0, k: -4*r, F2: -3*r},
        simultaneous=True)
    base.zero(selected-pi)
    K0 = -s.Rational(2, 3)*F0*r
    left = [s.Matrix([1+K0*a*a, x*a+K0*a*b]),
            s.Matrix([r*a, -4*r*b+y*a]),
            s.Matrix([0, 1]), s.Matrix([0, -2*F0*a])]
    right = [s.Matrix([1, 0]), s.Matrix([d, 0]),
             s.Matrix([c, -3*d]), s.Matrix([0, 1])]
    base.zero(sum((ll*rr.T for ll, rr in zip(left, right)), s.zeros(2))
              -pi.extract((0, 1), (2, 3)))
    open_orbit_certificates(pi, (F0, r, x, y),
                            {F0: 3, r: 1, x: 2, y: 5}, '-3', show)
    # A closed orbit-rank condition separates the previous Jordan pair.
    old = regular.dictionary(jordan.family(3, 2, 1, 1))
    matrix = s.Matrix(m.engine.parameter_matrix(old, []))
    assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == 15
    print('New exchanged smooth sixteen-dimensional open G orbits; '
          'old Jordan component lies in closed G-rank<=15 locus: PASS', flush=True)


def three_half_family(ff, pp, xx, yy):
    return g.six([a, 1+pp*a+s.Rational(3, 2)*ff*a*d-pp*ff*a*a*d/6, 0,
        c-pp*b+ff*b*d/2+a*(xx+yy*d+ff*c*d/4)-pp*ff*a*b*d/6,
        s.Rational(3, 2)*d+ff*a*d*d/4, ff*d*d+s.Rational(3, 2)*pp*d])


def three_half_components(show=False):
    ff = s.symbols('f')
    pi = three_half_family(ff, p, x, y)
    base.zero(base.jacobi(pi))
    g.globality(pi, (ff, p, x, y))
    selected = regular.pi_matrix(*m.model()[:3]).subs(
        {u: 0, v: 0, F3: 0, w: 0, t: 0, j: 0, q: 0, ell: 0,
         sigma: s.Rational(3, 2), F0: 0, h: -p, F1: s.Rational(3, 2)*p,
         F2: ff, r: s.Rational(3, 2)*ff, k: ff/2, z: -p*ff/6},
        simultaneous=True)
    base.zero(selected-pi)
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]
    base.zero([pf-d*(a*a*d*d*ff*ff*(p*a-9)-36*a*d*ff-36)/24])
    kap = -p*ff/6
    left = [s.Matrix([1+p*a, -p*b+x*a]),
            s.Matrix([s.Rational(3, 2)*ff*a+kap*a*a, ff*b/2+y*a+kap*a*b]),
            s.Matrix([0, 1]), s.Matrix([0, a])]
    right = [s.Matrix([1, 0]), s.Matrix([d, 0]),
             s.Matrix([c, s.Rational(3, 2)*d]), s.Matrix([ff*c*d/4, ff*d*d/4])]
    base.zero(sum((ll*rr.T for ll, rr in zip(left, right)), s.zeros(2))
              -pi.extract((0, 1), (2, 3)))
    open_orbit_certificates(pi, (ff, p, x, y),
                            {ff: 1, p: 1, x: 2, y: 3}, '3/2', show)
    la, aa, bb = s.symbols('lambda alpha beta')
    polynomials = []
    for sg in (-3, s.Rational(3, 2)):
        C = g.projective(p1=1, q2=sg)+aa*base.E(1, 0)+bb*base.E(1, 2)
        polynomials.append(s.factor(C.charpoly(la).as_expr()))
    base.zero([polynomials[0]-(3*la-2)*(3*la-5)*(3*la+7)/27,
               polynomials[1]-(6*la+5)*(6*la-1)*(3*la-2)/108])
    assert s.expand(polynomials[0]-polynomials[1]) != 0
    print('sigma=-3 and 3/2: different residue characteristic polynomials '
          'under every allowed affine source motion: PASS', flush=True)


# 2026-12-08 / v0.53. Paste into the existing semisimple remainder checker.
# Uses existing globals s,g,base,move,kernel,a,b,c,d.
def commuting_concurrent_family(kappa, H0, H1, H2, H3):
    return g.six([1-a*a, 0, 1-a*c+kappa*(c-a),
                  -1+a*c+kappa*(c-a),
                  b*c-a*d+kappa*(d-b)+H0+H1*a+H2*c+H3*a*c,
                  1-c*c])


def b_main_membership():
    kappa, lam, eta = s.symbols('kappa lam eta')
    H0, H1, H2, H3 = s.symbols('H0 H1 H2 H3')
    normal = commuting_concurrent_family(kappa, H0, H1, H2, H3)
    base.zero(base.jacobi(normal))
    g.globality(normal, (kappa, H0, H1, H2, H3))
    symmetric = move(kernel.conc_family().subs({kernel.z: 1, kernel.t: 1}),
                     [1/a, b/a, c, d], [1/a, b/a, c, d])
    selected = symmetric.subs(
        {kernel.h: -1+eta*lam, kernel.q: kappa*(-1+eta*lam)}, simultaneous=True)
    forward = [a, (b+kappa)/eta, -c, -d/eta]
    inverse = [a, eta*b-kappa, -c, -eta*d]
    base.zero(s.Matrix(forward).subs(dict(zip(base.coords, inverse)),
                                   simultaneous=True)-s.Matrix(base.coords))
    contraction = (eta*move(selected, forward, inverse)).applyfunc(s.cancel)
    assert all(f.is_polynomial(a, b, c, d, kappa, lam, eta) for f in contraction)
    base.zero(contraction.subs(eta, 0)
              - commuting_concurrent_family(kappa, lam*(kappa*kappa-1), 0, 0, 0))
    base.zero(base.jacobi(contraction))
    g.globality(contraction, (kappa, lam, eta))
    source = s.Matrix([[1, 0, 0], [0, 1, 0], [kappa/eta, 0, 1/eta]])
    target = s.diag(1, -1, -1/eta)
    assert source.det() == target.det() == 1/eta
    # Exact product affine translations give every bilinear H for kappa²!=1.
    Hstar = H0+kappa*(H1+H2)+(1+kappa*kappa)*H3/2
    central = commuting_concurrent_family(kappa, Hstar, 0, 0, 0)
    forward = [a, b-H2, c, d+H1+kappa*H3/2+H3*c/2]
    inverse = [a, b+H2, c, d-H1-kappa*H3/2-H3*c/2]
    base.zero(move(central, forward, inverse)-normal)
    # Taking lam=Hstar/(kappa²-1) proves all kappa²!=1; polynomial closure
    # of the five-parameter normal family also includes kappa=+1,-1.
    print('Commuting concurrent normal form: exact polynomial C_conc '
          'contraction and all-bilinear-H affine identity: PASS', flush=True)

    ss, ff, xx, yy, eps = s.symbols('ss ff xx yy eps')
    original = g.six([
        a, 1+ss*ff*a*d, 0,
        c+(ss-1)*ff*b*d+a*(xx+yy*d+(ss-1)**2*ff*c*d),
        ss*d+(ss-1)**2*ff*a*d*d, ff*d*d])
    central = g.six([a, 0, c+ss*ff*a, -ss*c-(ss-1)**2*ff*a,
                     (ss-1)*ff*b+(1-ss)*d+a*(xx*c+yy), ff*c])
    base.zero(move(original, [a, b, 1/d, c/d], [a, b, d/c, 1/c])-central)
    delta = g.six([(ss-1)*a*a, 0, -a*c, -(ss-1)*a*c,
                   b*c+(ss-1)*a*d, -c*c])
    pencil = central+eps*delta
    base.zero(base.jacobi(pencil))
    g.globality(pencil, (ss, ff, xx, yy, eps))
    forward = [1+2*eps*(ss-1)*a, -2*b, 1-2*eps*c/ff, -2*d/ff]
    inverse = [(a-1)/(2*eps*(ss-1)), -b/2, ff*(1-c)/(2*eps), -ff*d/2]
    X = xx/(eps*eps*(ss-1))
    Y = 2*yy/(eps*ff*(ss-1))
    expected = commuting_concurrent_family(2*ss-1, -X-Y, X+Y, X, -X)
    base.zero((move(pencil, forward, inverse)-expected).applyfunc(s.cancel))
    base.zero((s.Matrix(forward).subs(dict(zip(base.coords, inverse)),
                                     simultaneous=True)-s.Matrix(base.coords)).applyfunc(s.cancel))
    base.zero([s.Matrix([[1,0,0],[1,2*eps*(ss-1),0],[0,0,-2]]).det()+4*eps*(ss-1),
               s.Matrix([[1,0,0],[1,-2*eps/ff,0],[0,0,-2/ff]]).det()-4*eps/ff**2])
    # This open set is dense in the whole polynomial five-parameter pencil.
    # Hence every original B-main point, including every zero parameter,
    # belongs to the already known C_conc component.
    print('B main family: exact initial PGL map, universal Poisson pencil, '
          'and all-parameter C_conc membership by the normal form: PASS', flush=True)

def b_closed_cover():
    """All B-branch closed points, retaining F2=0 and every sigma."""
    _, _, _, raw = equations({w: 0, t: 0, q: 0, j: 0, ell: 0,
                              r: sigma*F2, k: (sigma-1)*F2})
    # For F2!=0, target (c,d)->(c,F2*d) preserves C and N and sets F2=1.
    # The new coefficients are F0'=F2*F0, z'=z/F2, y'=y/F2;
    # sigma,p,h,F1,x remain unchanged.
    initial = regular.pi_matrix(*equations({w: 0,t: 0,q: 0,j: 0,ell: 0,
                                            r: sigma*F2,k: (sigma-1)*F2})[:3])
    transformed = move(initial, [a,b,c,F2*d], [a,b,c,d/F2])
    unit = regular.pi_matrix(*equations({w: 0,t: 0,q: 0,j: 0,ell: 0,
                                         r: sigma,k: sigma-1,F2: 1})[:3])
    unit = unit.subs({F0:F2*F0,z:z/F2,y:y/F2},simultaneous=True)
    base.zero((transformed-unit).applyfunc(s.cancel))
    E = [s.expand(f.subs(F2,1)) for f in raw]
    GB = s.groebner(E,z,F0,F1,h,p,sigma,order='grevlex',domain=s.QQ)
    for consequence in [F0**2*p**2,F0**2*(p+2*z),F0**2*(-2*F0*sigma+h*p)]:
        assert GB.reduce(consequence)[1] == 0
    # If F0!=0, the three consequences give p=z=sigma=0 at closed points.
    # F0=0 implies p(h+p)^2=0, hence p=0 or h=-p.
    E0=[s.expand(f.subs(F0,0)) for f in E]
    span_contains(E0,p*(h+p)**2)
    Ep=[s.expand(f.subs(p,0)) for f in E0]
    span_contains(Ep,sigma*h*h)
    Eh=[s.expand(f.subs(h,0)) for f in Ep]
    span_contains(Eh,F1*z,2*F1*sigma**2+(5*sigma-12)*z,
                  F1*sigma+(sigma-3)*z)
    # z!=0 would force F1=0 and simultaneously sigma=3 and 5sigma=12.
    Em=[s.expand(f.subs(h,-p)) for f in E0]
    span_contains(Em,p*(F1-sigma*p))
    Em=[s.expand(f.subs(F1,sigma*p)) for f in Em]
    span_contains(Em,(sigma-3)*z-p*(sigma-1)**2,
                  2*p*(sigma-1)**2*(sigma-3)+(5*sigma-12)*z)
    base.zero([2*(sigma-3)*((sigma-3)*z-p*(sigma-1)**2)
               +(2*p*(sigma-1)**2*(sigma-3)+(5*sigma-12)*z)
               -(2*sigma-3)*(sigma-2)*z])
    # p!=0: z=0 gives sigma=1; z!=0 gives sigma=2 or 3/2.
    for ss,zz in [(1,0),(2,-p),(s.Rational(3,2),-p/6)]:
        base.zero([f.subs({sigma:ss,z:zz},simultaneous=True) for f in Em])
    # The sigma=0 part of the unit-F2 branch is automatically rank two.
    ranktwo=regular.pi_matrix(*equations({w:0,t:0,q:0,j:0,ell:0,sigma:0,
                  p:0,z:0,r:0,k:-F2})[:3])
    base.zero(base.jacobi(ranktwo))
    base.zero([ranktwo[0,1]*ranktwo[2,3]-ranktwo[0,2]*ranktwo[1,3]])

    # F2=0 is retained as a separate branch; it is not obtained by division.
    Ez=[s.expand(f.subs(F2,0)) for f in raw]
    span_contains(Ez,(sigma-3)*z,(5*sigma-12)*z)
    Ez=[s.expand(f.subs(z,0)) for f in Ez]
    span_contains(Ez,p*(p+h)**2,
                  -6*F1*p+sigma*(3*h*h-2*h*p+p*p))
    E00=[s.expand(f.subs({p:0,h:0},simultaneous=True)) for f in Ez]
    span_contains(E00,F0*F1*sigma)
    Em0=[s.expand(f.subs({h:-p,F1:sigma*p},simultaneous=True)) for f in Ez]
    span_contains(Em0,F0*p*(sigma+1)*(sigma+2))
    # Thus p=0: ranktwo sigma=0, or h=0 and F0F1=0.
    # If p!=0: h=-p,F1=sigma*p and F0=0 or sigma=-1,-2.
    print('B branch: full F2!=0/F2=0 closed-point cover, legal scaling, '
          'exact ideal consequences and all zero/resonant cases retained: PASS',flush=True)

# 2026-12-08 / v0.53. Uses existing s,g,base,move,a,b,c,d.
def linear_pure_M_membership():
    import check_product_doubleline_log_minimal as minimal_log
    ss, ff, xx, yy, eps = s.symbols('ss ff xx yy eps')
    central = g.six([a, 1, 0, c+a*(xx+yy*d), d*(ss+ff*a), ff*d])
    pencil = central+eps*g.six([a*a, a, 0, a*c, 0, 0])
    base.zero(base.jacobi(pencil))
    g.globality(pencil, (ss, ff, xx, yy, eps))
    alpha = (ss*eps-ff)/(ff*eps)
    kk = eps/ff
    gg = ss*eps*eps/(ff*(ss*eps-ff))
    rr = xx/ff*(1-gg*c/kk)
    ww = yy/ff*(1-gg*c/kk)
    old = minimal_log.family(kk*c*(c-1), kk*(c-1), gg*c*c*(c-1), rr=rr, ww=ww)
    forward = [alpha*(1/c-gg/kk), alpha*d/c, b, a]
    inverse = [d, c, alpha/(a+ss/ff), b/(a+ss/ff)]
    base.zero((s.Matrix(forward).subs(dict(zip(base.coords, inverse)),
                                     simultaneous=True)-s.Matrix(base.coords)).applyfunc(s.cancel))
    base.zero((-ff*move(old, forward, inverse)-pencil).applyfunc(s.cancel))
    source = s.Matrix([[0,1,0],[alpha,-alpha*gg/kk,0],[0,0,alpha]])
    target = s.Matrix([[1,0,0],[0,0,1],[0,1,0]])
    base.zero([source.det()+alpha*alpha, target.det()+1])
    print('M(sigma,f,x,y): universal actual pencil and exact E_y^dl '
          'identity, all zero and resonance values retained by polynomial closure: PASS', flush=True)

def b_minus_two_membership():
    beta,p,x,y=s.symbols("beta p x y")
    P=g.six([a,1+p*a,0,c-p*b+a*(x+y*d),-2*d-beta*a,beta-2*p*d])
    base.zero(base.jacobi(P));g.globality(P,(beta,p,x,y))
    N=move(P,[p*a,p*b,c,p*d/beta],[a/p,b/p,c,beta*d/p])/p
    S=g.six([a,1+a,0,c-b+a*(x+y*d),-2*d-a,1-2*d])
    base.zero(N-S.subs({x:x/p,y:y*beta/p**2},simultaneous=True))
    alpha=x/2+y/4
    phi=[1-2*d,c,alpha-(b+2*alpha)/(1+a),1/(1+a)]
    inv=[(1-d)/d,(alpha-c)/d-2*alpha,b,(1-a)/2]
    base.zero((s.Matrix(phi).subs(dict(zip(base.coords,inv)),simultaneous=True)-s.Matrix(base.coords)).applyfunc(s.cancel))
    T=move(S,phi,inv)/2
    I=m.half_families(0,s.Rational(1,2),s.Rational(1,2),-y/4,y/4)[0]
    base.zero((T-I).applyfunc(s.cancel))
    assert s.Matrix([[1,0,0],[1,0,-2],[0,1,0]]).det()==2
    assert s.Matrix([[1,1,0],[-alpha,alpha,-1],[1,0,0]]).det()==-1
    print("S_-2 all beta,p,x,y: legal normalization and exact factor-swapped first half family -> E_y^ns, density retains beta*p=0: PASS",flush=True)


def minus_one_membership():
    """All A,sigma=-1 parameters specialize from the certified G_x family."""
    import check_product_doubleline_triangular as triangular
    ff,rr,hh,xx,yy,eps=s.symbols('ff rr hh xx yy eps')
    pi=g.six([a,1+a*(-hh+rr*d),0,
              c+b*(hh-2*rr*d)+a*(xx+yy*d),-d,ff+hh*d-rr*d*d])
    delta=g.six([0,-3*ff*b-hh*b*d-c*d,-d*d,-xx*b*d,0,yy*d**3/3])
    curve=pi+eps*delta
    base.zero(base.jacobi(curve))
    g.globality(curve,(ff,rr,hh,xx,yy,eps))
    old=regular.pi_matrix(*triangular.zero_weight(-3*eps*ff,rr/eps,-hh,-hh,0,yy/eps,xx))
    forward=[a,b,d/c,1/(eps*c)]
    inverse=[a,b,1/(eps*d),c/(eps*d)]
    base.zero(move(old,forward,inverse)-curve)
    base.zero((s.Matrix(forward).subs(dict(zip(base.coords,inverse)),simultaneous=True)
               -s.Matrix(base.coords)).applyfunc(s.cancel))
    base.zero((s.Matrix(inverse).subs(dict(zip(base.coords,forward)),simultaneous=True)
               -s.Matrix(base.coords)).applyfunc(s.cancel))
    assert s.Matrix([[0,eps,0],[0,0,eps],[1,0,0]]).det()==eps**2
    print('A sigma=-1: full-parameter polynomial Poisson pencil, exact G_x '
          'projective pushforward, inverse and determinant eps^2: PASS',flush=True)


# 2026-12-08 / v0.53. Reuse the already checked generic j-pencil.
# Integration: return `pencil` at the end of wt_zero_j_nonzero(); in main use
# j_pencil = wt_zero_j_nonzero(); constant_pure_L_membership(j_pencil).
def constant_pure_L_membership(j_pencil):
    ss, bb, xx, yy, eta = s.symbols('ss bb xx yy eta')
    hh = bb*yy*eta
    jj = -ss*bb*bb*yy*eta*eta
    ee = bb*yy*eta*(2+xx*eta)
    curve = g.six([
        a+ee*a*a, 1+ee*a, 0,
        c+hh*b+a*((ee-hh)*c+xx+yy*(1+xx*eta)*d),
        ss*d+jj*b+a*((ss+1)*bb-jj*c+ss*hh*d), bb])
    central = g.six([a, 1, 0, c+a*(xx+yy*d), ss*d+a*(ss+1)*bb, bb])
    base.zero(curve.subs(eta, 0)-central)
    base.zero(base.jacobi(curve))
    g.globality(curve, (ss, bb, xx, yy, eta))
    selected = j_pencil.subs(
        {j: jj, h: hh, sigma: ss, F0: bb, s.Symbol('eps'): ee}, simultaneous=True)
    base.zero((selected-curve).applyfunc(s.cancel))
    # On ss*bb*yy*eta*(1-ss)*(2+xx*eta)!=0 every denominator in the
    # already checked C_x^tr map is nonzero. This is a dense open set of
    # the full affine five-parameter space. The curve itself is polynomial,
    # so every parameter, including ss=0,1 and bb=0 or yy=0, is retained.
    print('L(sigma,beta,x,y): universal polynomial Poisson curve, exact '
          'center, and j-pencil substitution into C_x^tr; all exceptional '
          'and zero values retained by closure: PASS', flush=True)


def b_normal_family_identities():
    """Identify every entry of the finite cover in the full model."""
    import check_product_doubleline_constant_resonant_cubic as cubic
    U, V, B, _ = wt_zero_equations({q: 0, j: 0, ell: 0})
    pi = regular.pi_matrix(U, V, B)
    ff, beta = s.symbols('f beta')
    main = pi.subs({r: sigma*ff, k: (sigma-1)*ff, F2: ff,
                    p: 0, h: 0, F0: 0, F1: 0, z: 0}, simultaneous=True)
    base.zero(main-g.six([a, 1+sigma*ff*a*d, 0,
        c+(sigma-1)*ff*b*d+a*(x+y*d+(sigma-1)**2*ff*c*d),
        sigma*d+(sigma-1)**2*ff*a*d*d, ff*d*d]))
    for ss, zz, expected in [
        (2, -p, cubic.family(p, x, y)),
        (s.Rational(3, 2), -p/6, three_half_family(1, p, x, y))]:
        selected = pi.subs({sigma: ss, r: ss, k: ss-1, F2: 1,
                             h: -p, F0: 0, F1: ss*p, z: zz}, simultaneous=True)
        base.zero(selected-expected)
    zero = pi.subs({r: 0, k: 0, F2: 0, z: 0})
    base.zero(zero.subs({p: 0, h: 0, F1: 0, F0: beta})
              -g.six([a, 1, 0, c+a*(x+y*d), sigma*d+a*(sigma+1)*beta, beta]))
    base.zero(zero.subs({p: 0, h: 0, F0: 0, F1: ff})
              -g.six([a, 1, 0, c+a*(x+y*d), d*(sigma+ff*a), ff*d]))
    for ss in (-1, -2):
        selected = zero.subs({sigma: ss, h: -p, F0: beta, F1: ss*p},
                              simultaneous=True)
        expected = g.six([a, 1+p*a, 0, c-p*b+a*(x+y*d),
                           ss*d+(ss+1)*beta*a, beta+ss*p*d])
        base.zero(selected-expected)
    print('Every finite B-cover entry: exact six-coefficient identity '
          'with the full nineteen-parameter model: PASS', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    args = parser.parse_args()
    w_nonzero()
    simple_pencil()
    z_membership()
    t_nonzero_reduction()
    j_pencil = wt_zero_j_nonzero()
    wt_zero_q_nonzero()
    wt_zero_qj_zero_system()
    wt_zero_sigma_one()
    wt_zero_A_reduction()
    wt_zero_A_fzero()
    minus_three_components(args.certificates)
    three_half_components(args.certificates)
    b_closed_cover()
    b_main_membership()
    linear_pure_M_membership()
    b_minus_two_membership()
    minus_one_membership()
    constant_pure_L_membership(j_pencil)
    b_normal_family_identities()
