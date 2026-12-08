"""Constant E10 boundary: complete semisimple slice and three resonances.

2026-12-08 / v0.51. Python 3 + SymPy. All 58 initial coefficients are
retained. Only rational constant pivots are used in the uniform slice.
The sigma=0,u!=0 branch is assigned using a legal shear and rank two.
The sigma=1,v!=0 branch is assigned by a triangle reduction and an I_x pencil.
The sigma=1/2,F3!=0 three-line branch has two complete normal families;
their component memberships are separate from the finite classification.
No exploration output or cached symbolic input is needed.
"""
import argparse
import sympy as s
import check_product_doubleline_nonzero_boundary as common
from check_product_doubleline_highest_proportional import move

g, base, regular, engine = common.g, common.base, common.regular, common.engine
a, b, c, d = base.coords
sigma, p, q, r, u, t, v, w, h, k, j, x, y, z, ell, F0, F1, F2, F3 = s.symbols(
    'sigma p q r u t v w h k j x y z ell F0 F1 F2 F3')
PARAMETERS = (sigma, p, q, r, u, t, v, w, h, k, j, x, y, z, ell,
              F0, F1, F2, F3)


def model():
    C = g.projective(p1=1, q2=sigma)
    D = g.projective(p0=p, p1=q, p2=r, p4=u, q0=t, q1=v, q2=w)
    H = g.projective(p0=h, p2=k, q0=j)
    ell0 = (2*q*h+3*j*r-3*k*t+(2*sigma-1)*t*r+y*v-(sigma+1)*F0*u)/6
    L = g.projective(p0=ell0, p2=ell)
    P = g.projective(p0=x, p1=-p-h, p2=y, p4=(sigma-1)*r-k,
                    q0=(sigma+1)*F0, q1=-j-sigma*t, q2=F1+sigma*h)
    k0 = ((sigma+1)*F0*r+q*x+p*(p+h)-t*y)/3
    k1 = ((sigma+1)*F0*u-j*r+k*t+(1-2*sigma)*t*r-y*v)/2
    k4 = (q-w)*k+h*u+(sigma-3)*ell
    kd = (sigma+1)*F0*u+j*r/2+k*t+(1-sigma/2)*t*r+y*v/2
    K = g.projective(p0=k0, p1=k1, p2=z, p3=j*u, p4=k4,
                    q0=h*t-F1*j, q1=v*(p-F1)/2, q2=kd)
    B = F0+F1*d+F2*d*d+F3*d**3-t*c-v*c*c/2-w*c*d-u*c*d*d
    U, V = common.matrices(base.E(1, 0), s.zeros(3), D, C, H, P, K, L)
    return U, V, B, (D, C, H, P, K, L)


def reduce_constants(U, V, B, equations):
    result = regular.row_reduce(U, V, B, equations)
    while True:
        old = len(result[3])
        result = regular.polynomial_eliminate(*result)
        result = regular.row_reduce(result[0], result[1], result[2], result[4])
        if len(result[3]) == old:
            return result


def parameter_rule():
    return dict(zip(base.bs[:4], (F0, F1, F2, F3))) | {
        base.xs[0]: q, base.xs[1]: w, base.xs[11]: j, base.xs[12]: k,
        base.xs[2]: p, base.xs[25]: sigma, base.xs[3]: t, base.xs[4]: r,
        base.xs[40]: -p-h, base.xs[42]: x, base.xs[44]: y, base.xs[5]: v,
        base.xs[52]: z, base.xs[60]: ell, base.xs[7]: u}


def rational_multiple_present(equations, expression):
    return any(value.is_Rational and value != 0
               for value in (s.cancel(f/expression) for f in equations if f))


def complete_slice():
    fixed = dict.fromkeys(base.xs[16:24]+base.xs[32:40], 0)
    fixed[base.xs[18]] = 1
    U = base.U.subs(fixed, simultaneous=True)
    V = base.V.subs(fixed, simultaneous=True)
    equations = base.coeffs(base.jacobi(regular.pi_matrix(U, V, base.B)), base.coords)
    assert len(equations) == 166
    U, V, B, free, equations = regular.row_reduce(U, V, base.B, equations)
    assert (len(free), len(equations)) == (37, 83)
    fixed_C = dict.fromkeys([base.xs[i] for i in (26, 27, 28)], 0)
    U, V, B = U.subs(fixed_C), V.subs(fixed_C), B.subs(fixed_C)
    equations = [s.expand(f.subs(fixed_C)) for f in equations]
    initial = regular.row_reduce(U, V, B, equations)
    assert (len(initial[3]), len(initial[4])) == (31, 77)
    result = reduce_constants(initial[0], initial[1], initial[2], initial[4])
    U, V, B, free, equations = result
    assert (len(free), len(equations)) == (19, 65)
    expected_U, expected_V, expected_B, _ = model()
    rule = parameter_rule()
    assert set(rule) == set(free)
    base.zero(U.subs(rule, simultaneous=True)-expected_U)
    base.zero(V.subs(rule, simultaneous=True)-expected_V)
    base.zero([B.subs(rule, simultaneous=True)-expected_B])
    named = [s.expand(f.subs(rule, simultaneous=True)) for f in equations]
    for necessary in (sigma*u, (sigma-1)*v, (2*sigma-1)*F3):
        assert rational_multiple_present(named, necessary)
    # The compact 10+8 residual equations are the full Jacobi equations.
    D, C, H, P, K, L = model()[3]
    F, Q = common.conditions(base.E(1, 0), s.zeros(3), D, C, H, P, K, L, expected_B)
    flat = sum((a**i*b**j*value for (i, j), value in F.items()), s.zeros(3))
    displayed = list(g.field(-flat))+[
        Q['N']+b*Q['M']+a*Q['D']+a*a*Q['K']+a*b*Q['L'],
        Q['C']+b*Q['H']+a*Q['P']+a*b*Q['K']+b*b*Q['L']]
    base.zero([actual-wanted for actual, wanted in zip(
        base.jacobi(regular.pi_matrix(expected_U, expected_V, expected_B)), displayed)])
    print('Full 58 coefficients: 37/83 -> semisimple 31/77 -> 19/65; '
          'displayed model, weight equations, and compact 10+8 system: PASS', flush=True)
    return result


def specialize(result, rule):
    U, V, B, _, equations = result
    return reduce_constants(U.subs(rule), V.subs(rule), B.subs(rule),
                            [s.expand(f.subs(rule)) for f in equations])


def zero_resonance(result):
    # Factorization gives F=eta*G. The same legal shear is used for all
    # eta; only deriving eta=F2/u uses the stated assumption u!=0.
    eta = s.symbols('eta')
    U, V, B, _ = model()
    factored = {sigma: 0, v: 0, F0: eta*t, F1: eta*w, F2: eta*u, F3: 0}
    pi = regular.pi_matrix(U, V, B).subs(factored, simultaneous=True)
    moved = move(pi, [a, b-eta*a, c-eta, d], [a, b+eta*a, c+eta, d])
    G = t+w*d+u*d*d
    base.zero([moved[0, 1]-a, moved[2, 3]+c*G,
               moved[0, 2].subs(a, 0)-1, moved[0, 3].subs(a, 0),
               moved[1, 2].subs({a: 0, b: 0})-c,
               moved[1, 3].subs({a: 0, b: 0})])

    U, V, B, free, equations = specialize(result, {base.xs[25]: 0})
    assert (len(free), len(equations)) == (13, 44)
    # In this slice F2=-m12-m4. Thus F=0 adds m12+m4=0.
    fixed = {base.bs[0]: 0, base.bs[1]: 0}
    equations = [s.expand(f.subs(fixed)) for f in equations]+[base.xs[12]+base.xs[4]]
    steps = [(base.xs[11], base.xs[11], 0, 1),
             (base.xs[12], base.xs[12], 0, 1),
             (base.xs[4], base.xs[4], 0, 0),
             (base.xs[2]+base.xs[40], base.xs[40], -base.xs[2], 1),
             (base.xs[2], base.xs[2], 0, 1),
             (base.xs[44], base.xs[44], 0, 1),
             (base.xs[42], base.xs[42], 0, 2)]
    for expression, variable, value, power in steps:
        assert rational_multiple_present(equations, expression*base.xs[7]**power)
        equations = [s.expand(f.subs(variable, value)) for f in equations]
        U, V, B = U.subs(variable, value), V.subs(variable, value), B.subs(variable, value)
    base.zero(equations)
    U, V, B = U.subs(fixed), V.subs(fixed), B.subs(fixed)
    expected_D = g.projective(p1=base.xs[0], p4=base.xs[7],
                             q0=base.xs[3], q2=base.xs[1])
    base.zero(U-base.E(1, 0)-a*expected_D)
    base.zero(V-g.projective(p1=1))
    family = g.six([a, 1+a*c*(q+u*d), a*G, c, 0, -c*G])
    base.zero(regular.pi_matrix(U, V, B).subs(
        {base.xs[0]: q, base.xs[1]: w, base.xs[3]: t, base.xs[7]: u})-family)
    base.zero(base.jacobi(family))
    g.globality(family, (q, u, t, w))
    base.zero([family[0, 1]*family[2, 3]-family[0, 2]*family[1, 3]
               +family[0, 3]*family[1, 2]])
    print('sigma=0,u!=0: actual boundary-preserving shear, full elimination '
          'to K=L=P=H=0, universal global rank-two family: PASS', flush=True)


def half_families(f, gg, kk, xx, yy):
    first = g.six([a, 1+2*a*(f-kk*d), 0,
                   c+b*(-2*f+kk*d)+a*(xx+yy*d), d/2,
                   d*(f-kk*d+gg*d*d)])
    second = g.six([a, 1-kk*a*d, 0,
                    c+kk*b*d+a*(xx+yy*d-kk*c*d/2),
                    d*(1-kk*a*d)/2, d*d*(gg*d-2*kk)])
    return first, second


def half_resonance(result):
    U, V, B, free, equations = specialize(result, {base.xs[25]: s.Rational(1, 2)})
    assert (len(free), len(equations)) == (13, 39)
    # If F3!=0 and B is a product of three lines, its c-linear coefficient
    # must vanish: m1=m3=0. The full equations then force m0=m11=0.
    forced = {base.xs[1]: 0, base.xs[3]: 0}
    equations = [s.expand(f.subs(forced)) for f in equations]
    for variable in (base.xs[0], base.xs[11]):
        assert rational_multiple_present(equations, base.bs[3]*variable)
        forced[variable] = 0
        equations = [s.expand(f.subs(variable, 0)) for f in equations]
    U, V, B = U.subs(forced), V.subs(forced), B.subs(forced)
    U, V, B, free, equations = reduce_constants(U, V, B, equations)
    assert (len(free), len(equations)) == (9, 6)
    ff, gg, kk, pp, rr, theta = s.symbols('ff gg kk pp rr theta')
    rule = {base.bs[0]: F0, base.bs[1]: ff, base.bs[3]: gg,
            base.xs[12]: kk, base.xs[2]: pp, base.xs[4]: rr,
            base.xs[40]: theta, base.xs[42]: x, base.xs[44]: y}
    residual = [s.expand(f.subs(rule)) for f in equations]
    expected = [
        9*F0*ff*rr+9*F0*kk*pp-21*F0*rr*theta+5*pp*theta*theta,
        -15*F0*rr*(2*kk+rr)-24*ff*ff*rr-24*ff*kk*pp
        +12*ff*rr*(pp+6*theta)+4*kk*pp*(3*pp+14*theta)
        -2*rr*theta*(4*pp+27*theta),
        F0*(ff+7*pp+2*theta),
        -45*F0*gg+4*ff*(5*kk-2*rr)+2*kk*pp-40*kk*theta
        +10*pp*rr-8*rr*theta,
        3*F0*(30*kk+rr)-24*ff*pp+12*pp*pp+16*pp*theta+6*theta*theta,
        gg*(pp+2*theta-2*ff)+(kk+rr)*(2*kk+rr)]
    assert all(rational_multiple_present(residual, f) for f in expected)

    # Legal diagonal changes preserve N and C and give
    # F_j' = F_j/(A*lambda^(j-1)). Thus F0,F3 both nonzero can be made 1.
    A, lam = s.symbols('A lam', nonzero=True)
    point = regular.pi_matrix(U, V, B).subs(rule, simultaneous=True)
    diagonal = move(point, [A*a, b, c/A, lam*d], [a/A, b, A*c, d/lam])
    changed = {F0: lam*F0/A, ff: ff/A, gg: gg/(A*lam*lam),
               pp: pp/A, theta: theta/A, kk: kk/(A*lam), rr: rr/(A*lam),
               x: x/(A*A), y: y/(A*A*lam)}
    base.zero(diagonal-point.subs(changed, simultaneous=True))
    normalized = {F0: 1, gg: 1, theta: -(ff+7*pp)/2}
    localized = [s.expand(f.subs(normalized, simultaneous=True)) for f in expected]
    assert list(s.groebner(localized, kk, rr, pp, ff, domain=s.QQ, order='grevlex')) == [1]

    # With F0=0 the first and fifth equations give pp*theta^2=0 and
    # 12pp^2+16pp*theta+6theta^2-24ff*pp=0.
    # If ff!=0, pp=0 forces theta=0, then rr=kk=0 and gg*ff=0,
    # a contradiction. Thus theta=0,pp=2ff,rr=-2kk.
    first_rule = {F0: 0, pp: 2*ff, theta: 0, rr: -2*kk}
    # If ff=0, the same two equations force pp=theta=0, and the last
    # factors as (kk+rr)(2kk+rr). The second branch is rr=-kk.
    second_rule = {F0: 0, ff: 0, pp: 0, theta: 0, rr: -kk}
    base.zero([f.subs(first_rule, simultaneous=True) for f in expected])
    base.zero([f.subs(second_rule, simultaneous=True) for f in expected])
    first, second = half_families(ff, gg, kk, x, y)
    base.zero(point.subs(first_rule, simultaneous=True)-first)
    base.zero(point.subs(second_rule, simultaneous=True)-second)
    for family in (first, second):
        base.zero(base.jacobi(family))
        g.globality(family, (ff, gg, kk, x, y))
    print('sigma=1/2,F3!=0, three-line branch: exact 9/6 slice, legal '
          'normalization, four-variable unit Groebner certificate, '
          'two complete global Poisson families: PASS', flush=True)


def first_family_membership():
    import check_product_doubleline_highest_mixed_double as ns
    forward = [1+4*c, d, (a+32*b+2)/(8*(a-2)), a/(a-2)]
    inverse = [2*d/(d-1), (8*c+1-2*d)/(16*(d-1)), (a-1)/4, b]
    matrices = (s.Matrix([[1, 0, 0], [1, 4, 0], [0, 0, 1]]),
                s.Matrix([[-2, 1, 0], [s.Rational(1, 4), s.Rational(1, 8), 4],
                          [0, 1, 0]]))
    assert [M.det() for M in matrices] == [4, 8]
    transformed = move(ns.family(), forward, inverse)/4
    expected = half_families(s.Rational(1, 2), (1+4*ns.e)/2, 1,
                             s.Rational(1, 8), -s.Rational(1, 8))[0]
    base.zero((transformed-expected).applyfunc(s.cancel))
    print('First half-resonance family: all-e exchange/projective identity '
          'with the defining E_x^ns sweep: PASS', flush=True)


def one_resonance(result):
    # Complete the square without changing N or C=(c,d).
    U, V, B, _ = model()
    initial = regular.pi_matrix(U, V, B).subs({sigma: 1, u: 0, F3: 0})
    normalized = move(initial, [a, b+t*a/v, c+w*d/v+t/v, d],
                      [a, b-t*a/v, c-w*d/v-t/v, d])
    square = F0+t*t/(2*v)+(F1+t*w/v)*d+(F2+w*w/(2*v))*d*d-v*c*c/2
    base.zero([normalized[0, 1]-a, normalized[2, 3]-square,
               normalized[0, 2].subs(a, 0)-1, normalized[0, 3].subs(a, 0),
               normalized[1, 2].subs({a: 0, b: 0})-c,
               normalized[1, 3].subs({a: 0, b: 0})-d])

    U, V, B, free, equations = specialize(result, {base.xs[25]: 1})
    assert (len(free), len(equations)) == (13, 31)
    fixed = {base.xs[1]: 0, base.xs[3]: 0}
    U, V, B = U.subs(fixed), V.subs(fixed), B.subs(fixed)
    equations = [s.expand(f.subs(fixed)) for f in equations]
    vv, pp, theta, jj = base.xs[5], base.xs[2], base.xs[40], base.xs[11]
    f0, f1, f2 = base.bs[:3]

    def in_span(target):
        polys = [s.Poly(f, *free) for f in equations+[target]]
        mons = sorted(set().union(*(set(f.monoms()) for f in polys)))
        matrix = s.Matrix([[f.coeff_monomial(mon) for mon in mons] for f in polys])
        assert matrix[:-1, :].rank() == matrix.rank(), target

    for target, rule in (
            (vv*base.xs[0], {base.xs[0]: 0}),
            (vv*theta, {theta: 0}),
            (vv*(f1-3*pp), {f1: 3*pp}),
            (vv*(base.xs[4]-2*f2), {base.xs[4]: 2*f2})):
        in_span(target)
        U, V, B = U.subs(rule), V.subs(rule), B.subs(rule)
        equations = [s.expand(f.subs(rule)) for f in equations]
    for target in (pp*jj, vv*base.xs[42], f2*jj, vv*base.xs[44]):
        in_span(target)
    rule = {base.xs[42]: 0, base.xs[44]: 0}
    U, V, B = U.subs(rule), V.subs(rule), B.subs(rule)
    equations = [s.expand(f.subs(rule)) for f in equations]
    for target in (f0*pp, f2*pp, 5*f0*f2+3*pp*pp):
        in_span(target)
    # p*(5F0F2+3p^2)-5F0*(pF2)=3p^3, so closed points have p=0.
    U, V, B = U.subs(pp, 0), V.subs(pp, 0), B.subs(pp, 0)
    equations = [s.expand(f.subs(pp, 0)) for f in equations]
    g.same_ideal(equations, [f0*f2, jj*f2], (f0, f2, jj, vv))
    ideal = s.groebner([f0*f2, jj*f2], f0, f2, jj, vv, a, b, domain=s.QQ)
    difference = list(U-base.E(1, 0)-a*g.projective(p2=2*f2, q1=vv))
    difference += list(V-g.projective(p1=1, q2=1)-b*g.projective(q0=jj)
                       -a*g.projective(q0=2*f0, q1=-jj))
    assert all(ideal.reduce(s.expand(value))[1] == 0 for value in difference)
    base.zero([B-f0-f2*d*d+vv*c*c/2])

    # F2!=0: a legal diagonalization and exchange gives a solved
    # constant two-boundary triangle with R=S=0.
    delta = s.symbols('delta', nonzero=True)
    rho = delta*delta/(2*v)
    triangle_branch = g.six([a, 1+2*rho*a*d, a*v*c, c, d, rho*d*d-v*c*c/2])
    forward = [v*c+delta*d, v*c-delta*d, a, b]
    inverse = [c, d, (a+b)/(2*v), (a-b)/(2*delta)]
    moved = move(triangle_branch, forward, inverse)/delta
    expected = g.six([a*b, -v/delta-a*c, -a/delta,
                      -v/delta+b*c, -b/delta, c/delta])
    base.zero(moved-expected)

    # F2=0: an actual polynomial pencil from the known I_x family.
    import check_product_doubleline_minimal as known
    eps = s.symbols('eps')
    pencil = g.six([a, 1, eps*b+a*v*c, c,
                    d+b*j+a*(2*F0-j*c), F0-(v+eps)*c*c/2])
    base.zero(base.jacobi(pencil))
    g.globality(pencil, (eps, v, j, F0))
    selected = known.family().subs({known.alpha: 0, known.lam: (v+eps)/(2*eps),
                                    known.p: 0, known.q: j/eps, known.r: 0,
                                    known.sigma: F0/eps}, simultaneous=True)
    base.zero(move(selected, [a, b, c, eps*d], [a, b, c, d/eps])-pencil)
    print('sigma=1,v!=0: legal square completion, full residual necessity, '
          'two branches, exact triangle reduction and I_x polynomial pencil: PASS', flush=True)


def second_family_orbit(show=False):
    from sympy.polys.matrices import DomainMatrix
    from check_product_triangle_zero_pure_components import integer_columns
    kk, gg, xx, yy, h = s.symbols('kappa g x y h')
    parameters = (kk, gg, xx, yy)
    pi = half_families(0, gg, kk, xx, yy)[1]
    base.zero(base.jacobi(pi))
    g.globality(pi, parameters)
    shifted = move(pi, [a, b+h*a, c+h, d], [a, b-h*a, c-h, d])
    base.zero((shifted-pi.subs(yy, yy-3*kk*h/2)).applyfunc(s.cancel))
    A, T, F = s.symbols('A T F', nonzero=True)
    scaled = move(pi, [A*a, T*b, T*c/A, F*d],
                  [a/A, b/T, A*c/T, d/F])/T
    wanted = pi.subs({kk: kk/(A*F), gg: gg/(A*F**2),
                      xx: T*xx/A**2, yy: T*yy/(A**2*F)}, simultaneous=True)
    base.zero((scaled-wanted).applyfunc(s.cancel))
    normalized = scaled.subs({A: kk**2/gg, F: gg/kk,
                              T: kk**4/(gg**2*xx), yy: 0}, simultaneous=True)
    point_rule = {kk: 1, gg: 1, xx: 1, yy: 0}
    base.zero((normalized-pi.subs(point_rule)).applyfunc(s.cancel))
    print('Second half family: universal affine shear/scaling; every '
          'kappa*g*x!=0 point is equivalent to (1,1,1,0): PASS', flush=True)
    point = regular.dictionary(pi.subs(point_rule))
    J = s.Matrix(engine.derivative_matrix(point))
    G = s.Matrix(engine.parameter_matrix(point, []))
    GS = s.Matrix(engine.parameter_matrix(point, [point]))
    D = s.Matrix(engine.parameter_matrix(point, [point]+[
        regular.dictionary(pi.diff(p).subs(point_rule)) for p in parameters]))
    mixed = s.Matrix(8, 8, engine.coordinates(point)[10:74])
    base.zero(J*D)
    certificates = []
    for label, matrix, expected in zip(('J', 'G', 'G+scale', 'D', 'mixed'),
                                      (J, G, GS, D, mixed), (65, 15, 16, 16, 4)):
        assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == expected
        data = integer_columns(matrix)
        certificate = engine.rank_certificate(data)
        assert certificate[0] == expected
        assert engine.det_mod([[data[i][j] for j in certificate[2]]
                               for i in certificate[1]]) == certificate[3]
        certificates.append(certificate[3])
        print(f'Second half family {label}: exact rank {expected}, '
              f'minor mod101 {certificate[3]}: PASS', flush=True)
        if show:
            print('  rows', certificate[1], flush=True)
            print('  columns', certificate[2], flush=True)
    return certificates


def ad_zero_jacobi_reduction():
    """An identity for a restricted search ansatz, not an exhaustive normal form."""
    A = s.Function('A')(a)
    B = s.Function('B')(d)
    P = s.Function('P')(a, d)
    S = s.Function('S')(a, d)
    R = s.Function('R')(a, b, c, d)
    pi = g.six([A, P, 0, R, S, B])
    expected = [
        A*s.diff(R, b)+P*s.diff(R, c)+A*s.diff(P, a)
            -S*s.diff(P, d)-P*s.diff(A, a),
        0, 0,
        S*s.diff(B, d)+P*s.diff(S, a)-B*s.diff(S, d)
            -S*s.diff(R, b)-B*s.diff(R, c)]
    assert all(s.expand(x-y) == 0 for x, y in zip(base.jacobi(pi), expected))
    print('ad=0 search ansatz: exactly two displayed Jacobi expressions: PASS', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificates", action="store_true")
    args = parser.parse_args()
    result = complete_slice()
    zero_resonance(result)
    half_resonance(result)
    first_family_membership()
    one_resonance(result)
    second_family_orbit(args.certificates)
    ad_zero_jacobi_reduction()


if __name__ == '__main__':
    main()
