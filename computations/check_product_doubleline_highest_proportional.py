"""All closed points with proportional nonzero highest coefficients.

2026-12-08 / v0.47. Python 3 + SymPy; exact rational polynomial algebra.
The proof uses the complete 48+10 input, source shear, and minimal L.
All four centralizer types, including u=0, are retained.  Squared
coefficients are set to zero only for the classification of closed points.
Component recognition for rho and chi is checked in the separate
check_product_triangle_zero_pure_components.py.
"""
import sympy as s
import check_product_doubleline_log_general as g

base, regular = g.base, g.regular
a, b, c, d = base.coords
comm, field, lie, wedge = g.comm, g.field, g.lie, g.wedge
L = g.projective(q0=1)


def coefficient_list(expressions):
    return base.coeffs(expressions, (c, d))


def linear_equations(D, C, S, B, flat=False):
    equations = coefficient_list([
        lie(field(S), B)-wedge(field(C), field(L)),
        s.diff(B, d)+wedge(field(D-S), field(L))])
    if flat:
        equations += list(comm(L, C)-comm(D, S)-2*L)
    return equations


def equations(D, C, P, S, B):
    H = D-S
    result = (list(comm(S, L))+list(comm(D, C)-H)
              +list(comm(L, C)-comm(D, S)-2*L)
              +list(comm(D, P))+list(comm(L, P)))
    result += linear_equations(D, C, S, B)
    result += coefficient_list([
        wedge(field(P), field(L)),
        lie(field(D), B)+wedge(field(C), field(L)),
        lie(field(C), B)+wedge(field(C), field(H)),
        lie(field(P), B)+wedge(field(S), field(P))])
    return result


def pi_matrix(D, C, P, S, B):
    return regular.pi_matrix(a*D+a*b*L, C+b*(D-S)+a*P+b*b*L, B)


def coordinate_vector(D, C, B):
    polynomial = s.Poly(B, c, d)
    return s.Matrix(g.coefficients(D)+g.coefficients(C)
                    +[polynomial.coeff_monomial(base.B.diff(x))
                      for x in base.bs])


def full_linear_solution(S, D, C, B, parameters, flat=False):
    """Check a displayed affine parametrization of all 26 D,C,B variables.

    The symbolic rank calculation is over the coefficient field.  The
    manuscript's direct coefficient solution divides only by the declared
    nonzero s or u.  Their zero cases are checked separately below.
    """
    M, ms = g.generic('linear_d')
    N, ns = g.generic('linear_c')
    raw = linear_equations(M, N, S, base.B, flat)
    A, rhs = s.linear_eq_to_matrix(raw, ms+ns+tuple(base.bs))
    candidate = coordinate_vector(D, C, B)
    base.zero(A*candidate-rhs)
    derivative = candidate.jacobian(parameters)
    assert derivative.rank() == len(parameters) == 26-A.rank()


def span_contains(actual, expected):
    """Polynomial identities with constant rational coefficients suffice."""
    expressions = [s.expand(x) for x in actual if x != 0]
    targets = [s.expand(x) for x in expected if x != 0]
    variables = sorted(set().union(*(x.free_symbols for x in expressions+targets)), key=str)
    polys = [s.Poly(x, *variables, domain=s.QQ) for x in expressions+targets]
    monomials = sorted(set().union(*(set(x.monoms()) for x in polys)))
    matrix = s.Matrix([[p.coeff_monomial(m) for m in monomials] for p in polys])
    assert matrix[:len(expressions), :].rank() == matrix.rank()


def same_span(actual, expected):
    span_contains(actual, expected)
    span_contains(expected, actual)


def substitute(equations_, rule):
    return [s.factor(x.subs(rule, simultaneous=True)) for x in equations_]


def numerators(equations_):
    return [s.factor(s.cancel(x).as_numer_denom()[0]) for x in equations_]


def move(pi, forward, inverse):
    jac = s.Matrix(forward).jacobian(base.coords)
    return (jac*pi*jac.T).subs(dict(zip(base.coords, inverse)), simultaneous=True)


def pfaffian(pi):
    return s.factor(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])


def source_shear_and_centralizers():
    data = [g.generic(name) for name in ('c', 'd', 'h', 'p', 'k', 'l')]
    C, D, H, P, K, LL = [item[0] for item in data]
    shear = s.symbols('shear')
    pi = regular.pi_matrix(a*D+a*a*K+a*b*LL,
                           C+b*H+a*P+a*b*K+b*b*LL, base.B)
    moved = move(pi, [a, b+shear*a, c, d], [a, b-shear*a, c, d])
    expected = regular.pi_matrix(a*D+a*a*(K-shear*LL)+a*b*LL,
        C+b*H+a*(P+shear*(D-H))+a*b*(K-shear*LL)+b*b*LL, base.B)
    base.zero(moved-expected)
    M, ms = g.generic('centralizer')
    g.span_is_kernel(list(comm(M, L)), ms,
        [g.projective(p0=1), g.projective(p1=1),
         g.projective(q0=1), g.projective(q1=1)], g.coefficients)
    g.span_is_kernel(list(comm(M, L))+coefficient_list([wedge(field(M), field(L))]),
        ms, [g.projective(q0=1), g.projective(q1=1)], g.coefficients)
    E = g.projective(q2=-2)
    ad = s.Matrix.hstack(*[s.Matrix(g.coefficients(comm(E, m))) for m in base.target])
    x = s.symbols('x')
    assert s.factor(ad.charpoly(x).as_expr()) == x**4*(x-2)**2*(x+2)**2
    t, q0, q1, p, q = s.symbols('t q0 q1 p q')
    S = t*L
    D, C = -t*L, g.projective(q0=q0, q1=q1, q2=-2)
    P = g.projective(q0=p, q1=q)
    base.zero(equations(D, C, P, S, 0))
    assert pfaffian(pi_matrix(D, C, P, S, 0)) == 0
    print('Full source shear, four-dimensional centralizer, vertical P, scalar S rank two: PASS', flush=True)


def vertical_nonconstant_S():
    p0, p1, r0, r1, q0, q1, p, q = s.symbols('p0 p1 r0 r1 q0 q1 p q')
    fs = s.symbols('f0:4')
    S = g.projective(q1=1)
    D = g.projective(p0=p0, p1=p1, q0=r0, q1=r1, q2=2*p1)
    C = g.projective(p1=-p0, p3=-p1, q0=q0, q1=q1, q2=p0-2)
    B = sum(x*c**i for i, x in enumerate(fs))-(p0+p1*c)*d
    P = g.projective(q0=p, q1=q)
    full_linear_solution(S, D, C, B, (p0, p1, r0, r1, q0, q1)+fs, flat=True)
    raw = equations(D, C, P, S, B)
    span_contains(raw, [p1, p0*(p0-1)])
    zero_branch = substitute(raw, {p0: 0, p1: 0})
    same_span(zero_branch, [r0, r1+1, *fs])
    one_branch = substitute(raw, {p0: 1, p1: 0})
    same_span(one_branch, [r1-1, q1, p, q, fs[0]-q0, fs[1]-r0, fs[2]-1, fs[3]])
    zero_rule = {p0: 0, p1: 0, r0: 0, r1: -1, **dict.fromkeys(fs, 0)}
    assert pfaffian(pi_matrix(D, C, P, S, B).subs(zero_rule)) == 0
    conic = s.Matrix([[q0, r0/2, -s.Rational(1, 2)],
                      [r0/2, 1, 0], [-s.Rational(1, 2), 0, 0]])
    assert s.factor(conic.det()) == -s.Rational(1, 4)
    print('S=c*d_d: complete ten-parameter linear reduction and both closed-point branches: PASS', flush=True)


def semisimple_first_component():
    ss, t, r0, r1, r2, q0, q1, q2, p, q = s.symbols('s t r0 r1 r2 q0 q1 q2 p q')
    f0, f1, f2, f3, f4, f5 = fs = s.symbols('f0:6')
    S = g.projective(p1=ss, q0=t)
    D = g.projective(p0=-f2, p1=ss-f4, p4=-2*f5, q0=r0, q1=r1, q2=r2)
    C = g.projective(p0=-ss*f0+t*f2, p1=t*f4, p2=-ss*f2,
        p3=ss*f3, p4=2*t*f5, q0=q0, q1=q1, q2=q2)
    B = f0+f1*c+f2*d+f3*c*c+f4*c*d+f5*c*d*d
    P = g.projective(q0=p, q1=q)
    full_linear_solution(S, D, C, B, fs+(r0, r1, r2, q0, q1, q2))
    same_span(list(comm(L, C)-comm(D, S)-2*L), [q2+r2*t+2, ss*(r1+f3)])
    rule = {q2: -2-r2*t, r1: -f3}
    raw = substitute(equations(D, C, P, S, B), rule)
    span_contains(raw, [f5])
    raw = substitute(raw, {f5: 0})
    span_contains(raw, [ss*f2])
    raw = substitute(raw, {f2: 0})
    span_contains(raw, [f4, r2])
    raw = substitute(raw, {f4: 0, r2: 0})
    span_contains(raw, [ss*f3*f3])
    raw = substitute(raw, {f3: 0})
    span_contains(raw, [ss*ss*f0])
    raw = substitute(raw, {f0: 0})
    span_contains(raw, [r0+t, ss*q1, f1, ss*p, ss*q])
    normal_D = g.projective(p1=ss, q0=-t)
    normal_C = g.projective(q0=q0, q2=-2)
    base.zero(equations(normal_D, normal_C, s.zeros(3), S, 0))
    pi = pi_matrix(normal_D, normal_C, s.zeros(3), S, 0)
    pi_s = g.six([a, ss*a*c, a*b, 0, b*b-2*d, 0])
    base.zero(move(pi, [a, b-t, c, d-(q0-t*t)/2],
                         [a, b+t, c, d+(q0-t*t)/2])-pi_s)
    rho = g.six([a, a*c, a*b, 0, b*b-2*d, 0])
    base.zero(move(pi_s, [a, ss*b, c, ss*ss*d],
                            [a, b/ss, c, d/(ss*ss)])/ss-rho)
    base.zero(base.jacobi(rho))
    assert pfaffian(rho) != 0
    print('S=(s*c,t), s!=0: full coefficient elimination and rho normalization: PASS', flush=True)


def translation_first_component():
    u, r0, r1, r2, q0, q1, q2, p, q = s.symbols('u r0 r1 r2 q0 q1 q2 p q')
    fs = s.symbols('f0:8')
    f0, f1, f2, f3, f4, f5, f6, f7 = fs
    S = g.projective(p0=1, q1=u)
    D = g.projective(p0=1-f2, p1=-f4, p2=-2*f5, p3=-f7,
                     q0=r0, q1=r1, q2=r2)
    C = g.projective(p0=f1, p1=2*f3+u*f2, p2=f4,
        p3=3*f6+u*f4, p4=2*f7+2*u*f5, q0=q0, q1=q1, q2=q2)
    B = f0+f1*c+f2*d+f3*c*c+f4*c*d+f5*d*d+f6*c**3+f7*c*c*d
    P = g.projective(q0=p, q1=q)
    full_linear_solution(S, D.subs(f7, 0), C.subs(f7, 0), B.subs(f7, 0),
        fs[:7]+(r0, r1, r2, q0, q1, q2))
    full_linear_solution(S.subs(u, 0), D, C.subs(u, 0), B,
        fs+(r0, r1, r2, q0, q1, q2))
    same_span(linear_equations(D, C, S, B, flat=True),
        [u*f7, 2*u*f5+f7, 2*u*f4+3*f6+u*r2,
         u*f2+q2+r1-u+2])
    raw = equations(D, C, P, S, B)
    nonzero = substitute(raw, {f5: 0, f7: 0,
        r2: -2*f4-3*f6/u, q2: u*(1-f2)-r1-2})
    span_contains(numerators(nonzero), [f4, f6*f6])
    zero = substitute(raw, {u: 0, f6: 0, f7: 0, q2: -r1-2})
    span_contains(zero, [r2-f4])
    zero = substitute(zero, {r2: f4})
    A0 = f4*(r1-1)+2*f5*q1
    B0 = f5*(2*f3+r1+3)-f4*f4
    C0 = f5*(r1-2*f3)
    E0 = 2*f3*f3+3*f3*r1+2*f3+2*f4*q1
    span_contains(zero, [A0, B0, C0, E0])
    base.zero([f5*E0-f4*A0-(r1-1)*B0+(r1+f3+2)*C0-3*f5])
    print('S=(1,u*c): full ten-coefficient linear input, u!=0 and u=0 high-degree elimination: PASS', flush=True)


def reduced_translation_equations():
    u, r, v, x, y, z, p, q, lam, mu, f = s.symbols('u r v x y z p q lam mu f')
    S = g.projective(p0=1, q1=u)
    D = g.projective(p0=1-lam, q0=r, q1=v)
    C = g.projective(p0=y, p1=2*mu+u*lam, q0=z, q1=x,
                     q2=u*(1-lam)-v-2)
    P = g.projective(q0=p, q1=q)
    B = f+y*c+lam*d+mu*c*c
    core = [2*lam*u*v+2*mu*v-u*v+u+v*v+v,
        lam*lam*u+2*lam*mu-lam*u+lam-2*mu,
        -2*lam*mu+lam*u+lam*v+4*mu,
        lam*(2*lam*u+2*mu-u+v+2),
        2*lam*mu*u-lam*u*u+lam*u*v+2*mu*mu-3*mu*u+3*mu*v+2*mu]
    residual = core+[
        lam*r*u+lam*x-r*u+r*v+r+v*y-x, q*(lam-1),
        -2*f*mu-f*u+f*v+2*f+2*lam*z+r*y+y*y,
        lam*r-lam*y+2*y,
        lam*r*u+lam*u*y+2*lam*x+2*mu*r+2*mu*y-2*u*y+2*v*y+2*y,
        p*(lam+1), q*(lam+1)]
    assert len(residual) == 12
    same_span(equations(D, C, P, S, B), residual)
    eliminated = [lam*lam*u+lam*u+lam+2*mu,
        -lam*lam*u*u+lam*u*u-lam*u-u*v+u+v*v+v,
        lam*(v-u), lam*(lam*lam*u-lam*u+lam-2)]
    g.same_ideal(core, eliminated, (mu, v, lam, u))
    conic_branch = {u: (2-lam)/(lam*(lam-1)),
        v: (2-lam)/(lam*(lam-1)), mu: -1/(lam-1)}
    base.zero(substitute(core, conic_branch))
    Q = s.Matrix([[f, y/2, lam/2], [y/2, mu, 0], [lam/2, 0, 0]])
    assert s.factor(Q.det()) == -lam*lam*mu/4
    relation = v*v+(1-u)*v+u
    assert relation.subs(v, 1) == 2
    assert s.expand(relation.subs(u, v+2)) == 2
    zero_branch = substitute(residual, {lam: 0, mu: 0})
    span_contains(zero_branch, [y, p, q])
    reduced = substitute(zero_branch, {y: 0, p: 0, q: 0})
    same_span(reduced, [relation, f*(v-u+2), x-r*(v-u+1)])
    print('Reduced translation: all twelve residual equations, exact four-generator ideal, conic/zero split: PASS', flush=True)


def chi_normalization():
    v, r, z = s.symbols('v r z')
    u = v*(v+1)/(v-1)
    k = 2/(v-1)
    x = r*(v-u+1)
    S = g.projective(p0=1, q1=u)
    D = g.projective(p0=1, q0=r, q1=v)
    C = g.projective(q0=z, q1=x, q2=u-v-2)
    pi = pi_matrix(D, C, s.zeros(3), S, 0)
    base.zero(equations(D, C, s.zeros(3), S, 0))
    chi = g.six([a, a, a*(v*c+b), 0, b*b-k*v*b*c+k*d, 0])
    gamma = x/k
    forward = [a, b, c-r/(v*k), d+gamma*c+z/k]
    inverse = [a, b, c+r/(v*k), d-gamma*(c+r/(v*k))-z/k]
    base.zero(move(pi, forward, inverse)-chi)
    forward0 = [a, b+r/2, c, d-r*c/2+r*r/8-z/2]
    inverse0 = [a, b-r/2, c, d+r*c/2-r*r/8+z/2]
    base.zero(move(pi.subs(v, 0), forward0, inverse0)-chi.subs(v, 0))
    base.zero(base.jacobi(chi))
    g.globality(((v-1)*chi).applyfunc(s.cancel), (v,))
    assert pfaffian(chi) != 0
    print('All residual parameters: exact chi_v normalization including v=0, globality and full Jacobi: PASS', flush=True)


def main():
    source_shear_and_centralizers()
    vertical_nonconstant_S()
    semisimple_first_component()
    translation_first_component()
    reduced_translation_equations()
    chi_normalization()


if __name__ == '__main__':
    main()
