"""Two complete membership results in the remaining constant E10 slice.

2026-12-08 / v0.52. Python 3 + SymPy, exact arithmetic over QQ.
The previously certified full nineteen-parameter slice is imported.
Here u=v=F3=0, but every other coefficient, including K and L, remains.
For w!=0 the entire slice is assigned using the conic-line theorem or
an exact reduction to the triangle R=0 slice. A second universal pencil
assigns the displayed Psi family. The w=0,t!=0 branch is reduced to a
four-parameter normal form, leaving only the displayed Z(j,sigma) family
unassigned. The w=t=0 slice is not exhausted here.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_minimal_constant as m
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
          'all-sigma closed normal form; only Z(j,sigma) left unassigned: PASS', flush=True)


if __name__ == '__main__':
    w_nonzero()
    simple_pencil()
    t_nonzero_reduction()
