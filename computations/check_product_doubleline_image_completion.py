"""All closed completions of the common-image double-line boundary.

2026-12-08 / v0.40. Python 3 + SymPy; no scratch inputs.
The full 64 mixed + 10 second-pure coefficients are retained before fixing
U|a=0=E10+bE12. Rational row operations and polynomial eliminations are
isomorphisms of coefficient algebras. Subsequent radical comparisons concern
closed points of this fixed-pure chart, not the full Poisson local scheme.
General rank-four component membership is not asserted by this checker.
"""
import sympy as s
import check_product_doubleline_regular as regular

base, engine = regular.base, regular.engine
a, b, c, d = base.coords
m, bs = base.xs, base.bs
E = base.E
H = s.diag(-1, 2, -1)/3
h, z, t, v, k, u, w, r, ell = s.symbols('h z t v k u w r ell')


def Hk(value):
    return s.diag(-value-1, 2-value, 2*value-1)/3


def families():
    """The nine polynomial families in the text (overlapping at boundaries)."""
    U = s.Matrix([
        [-a*(1+a*t), -a*a, -a*(1+b+a*u)],
        [(1+a*t)**2, a*(1+a*t), (1+a*t)*(b+a*u)+a*t],
        [0, 0, 0]])
    V = s.Matrix([
        [-a*b*t-b-(k+1)/3, -a*b,
         -a*b*u+a*((1-k)*u-r)-b*b-b*k],
        [a*b*t*t-a*u*t+b*t-u+t, a*b*t-a*u+(2-k)/3,
         a*b*u*t+a*((k-1)*u*t-u*u+r*t)+b*b*t+b*(k*t-u)+r],
        [1+a*t, a, a*u+b+(2*k-1)/3]])
    result = {'O': (U, V, d*d*((k-1)*(c+t)-r*d))}
    M = s.diag(-h-z, 2*h-z, -h+2*z)/3+t*E(2, 0)-v*E(0, 2)
    result['L'] = (E(1, 0)+b*E(1, 2)+a*M, H, -c*(t+z*d+v*d*d))
    result['N'] = ((1+a*h)*E(1, 0)+b*E(1, 2),
                   H+(a*z-b*h)*E(1, 0)+a*t*E(1, 2), s.S.Zero)
    U = E(1, 0)+b*E(1, 2)+a*(h*H-E(0, 2))
    V = Hk(k)-k*b*E(0, 2)
    B = (k-1)*c*d*d
    result['K'] = (U, V, B)
    result['Kminus'] = (U.subs(h, 0)+a*u*E(1, 0),
                        V.subs(k, -1)-b*u*E(1, 0), B.subs(k, -1)-u*d)
    result['Ktwo'] = (U.subs(h, 0)+a*a*v*E(1, 2),
                      V.subs(k, 2)+a*v*E(1, 0)+a*b*v*E(1, 2), B.subs(k, 2))
    result['Khalf'] = (U.subs(h, 0), V.subs(k, s.Rational(1, 2)),
                       B.subs(k, s.Rational(1, 2))+r*d**3)
    result['Kone0'] = (U+a*(-h*w*E(1, 0)+u*E(1, 2)),
                       V.subs(k, 1)+a*(h*w*H-h*w*w*E(1, 0)+w*(w+u)*E(1, 2)),
                       s.S.Zero)
    result['Kone1'] = (U.subs(h, 0)+a*u*E(1, 2),
                       V.subs(k, 1)+(a*v+r)*E(1, 2), -r*d**3)
    return result


def global_coefficients(pi):
    parameters = sorted(pi.free_symbols-set(base.coords), key=str)
    polynomials = {ij: s.Poly(s.expand(pi[ij]), *parameters) for ij in engine.PAIRS}
    monomials = set().union(*(set(P.monoms()) for P in polynomials.values()))
    for mon in monomials:
        coefficient = s.zeros(4)
        for ij, poly in polynomials.items():
            coefficient[ij] = poly.coeff_monomial(mon)
            coefficient[ij[::-1]] = -coefficient[ij]
        engine.coordinates(regular.dictionary(coefficient))


def verify_families():
    answer = families()
    for name, (U, V, B) in answer.items():
        pi = regular.pi_matrix(U, V, B)
        base.zero(base.jacobi(pi))
        global_coefficients(pi)
        assert U.subs(a, 0) == E(1, 0)+b*E(1, 2)
        if name in ('L', 'N'):
            base.zero([pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]])
    base.zero([answer['Kminus'][2]+d*(2*c*d+u)])
    conic_matrix = s.Matrix([[u, 0, 0], [0, 0, 1], [0, 1, 0]])
    assert conic_matrix.det() == -u
    print('Nine universal global Poisson families; exact boundary; L and N rank <=2: PASS', flush=True)
    return answer


def reduce_chart(chart, rule, eliminate=True):
    U, V, B, _, eq = chart
    U, V, B = [q.subs(rule, simultaneous=True) for q in (U, V, B)]
    eq = [s.expand(q.subs(rule, simultaneous=True)) for q in eq]
    out = regular.row_reduce(U, V, B, eq)
    return regular.polynomial_eliminate(*out) if eliminate else out


def proportional_member(equations, polynomial):
    """A nonzero rational multiple occurs among the displayed equations."""
    variables = sorted(set().union(*(q.free_symbols for q in equations), polynomial.free_symbols), key=str)
    target = s.Poly(polynomial, *variables).monic().as_expr()
    assert any(q != 0 and s.Poly(q, *variables).monic().as_expr() == target for q in equations)


def radical_certificate(chart, generators, extra=()):
    """Both inclusions: I lies in the stated radical J; powers of J generators lie in I.

    Radicality of J is supplied by its explicit prime decomposition in the text.
    Extra equations implement localization only at the explicitly excluded k=1.
    """
    _, _, _, free, equations = chart
    equations = equations+list(extra)
    free = sorted(set(free).union(*(q.free_symbols for q in extra)), key=str)
    actual = s.groebner(equations, *free, domain=s.QQ, order='grevlex')
    expected = s.groebner(generators+list(extra), *free, domain=s.QQ, order='grevlex')
    assert all(expected.reduce(q)[1] == 0 for q in equations)
    powers = []
    for polynomial in generators:
        for exponent in range(1, 9):
            if actual.reduce(s.expand(polynomial**exponent))[1] == 0:
                powers.append(exponent)
                break
        else:
            raise AssertionError(('Missing radical inclusion', polynomial))
    return powers


def match(chart, rule, wanted):
    for actual, expected in zip(chart[:3], wanted):
        difference = actual.subs(rule, simultaneous=True)-expected
        base.zero(list(difference) if isinstance(difference, s.MatrixBase) else [difference])


def full_completion():
    answer = verify_families()
    rule = dict.fromkeys(m[16:24]+m[32:40], 0)
    rule.update({m[18]: 1, m[36]: 1})
    U, V, B = base.U.subs(rule), base.V.subs(rule), base.B
    eq = base.coeffs(base.jacobi(regular.pi_matrix(U, V, B)), base.coords)
    assert len(eq) == 181
    chart = regular.row_reduce(U, V, B, eq)
    assert (len(chart[3]), len(chart[4])) == (33, 75)
    proportional_member(chart[4], m[57]**2)
    eq = [s.expand(q.subs(m[57], 0)) for q in chart[4]]
    proportional_member(eq, (m[9]-2*m[8])**2)
    eq = [s.expand(q.subs(m[9], 2*m[8])) for q in eq]
    proportional_member(eq, m[54]-m[8]**2)
    eq = [s.expand(q.subs(m[54], m[8]**2)) for q in eq]
    for polynomial in [m[8]*(m[1]-m[8]), m[8]*(m[7]-1),
                       m[8]**2*(m[0]-2*m[8]), m[3]*m[8]**2]:
        proportional_member(eq, polynomial)
    closed = {m[57]: 0, m[9]: 2*m[8], m[54]: m[8]**2}
    opened = reduce_chart(chart, closed | {
        m[8]: 1, m[9]: 2, m[54]: 1, m[1]: 1, m[0]: 2, m[3]: 0, m[7]: 1})
    assert (len(opened[3]), len(opened[4])) == (5, 2)
    relation = m[12]-m[25]*m[60]+m[55]
    assert radical_certificate(opened, [relation]) == [2]
    match(opened, {m[12]: k*t-u, m[25]: k, m[28]: r, m[55]: u, m[60]: t}, answer['O'])
    zero = reduce_chart(chart, {m[57]: 0, m[9]: 0, m[54]: 0, m[8]: 0}, eliminate=False)
    assert (len(zero[3]), len(zero[4])) == (28, 54)
    for polynomial in [m[25]*m[1], m[25]*m[3], m[25]*(m[7]-1)]:
        proportional_member(zero[4], polynomial)
    normalized_zero = reduce_chart(zero, {m[25]: 0, m[26]: 0, m[28]: 0, m[12]: 0})
    assert (len(normalized_zero[3]), len(normalized_zero[4])) == (10, 32)
    radical_zero = [m[43], m[58], m[60]] + [q*p for q in (m[0], m[1], m[3], m[7])
                                          for p in (m[2], m[42], m[44])]
    powers_zero = radical_certificate(normalized_zero, radical_zero)
    all_zero = dict.fromkeys(normalized_zero[3], 0)
    match(normalized_zero, all_zero | {m[0]: h, m[1]: z, m[3]: t, m[7]: v}, answer['L'])
    match(normalized_zero, all_zero | {m[2]: h, m[42]: z, m[44]: t}, answer['N'])
    normalized_k = reduce_chart(zero, {m[1]: 0, m[3]: 0, m[7]: 1,
                                       m[26]: 0, m[28]: 0, m[12]: 0})
    assert (len(normalized_k[3]), len(normalized_k[4])) == (8, 19)
    radical_k = [m[40], m[44], m[4], m[0]*m[2], m[0]*m[42], m[0]*bs[3],
                 (m[25]+1)*m[2], (m[25]-2)*m[42], (2*m[25]-1)*bs[3]]
    inversion = s.Symbol('invert_kminus1')
    powers_k = radical_certificate(normalized_k, radical_k, [inversion*(m[25]-1)-1])
    all_zero = dict.fromkeys(normalized_k[3], 0)
    for name, assignment in [
            ('K', {m[0]: h, m[25]: k}),
            ('Kminus', {m[25]: -1, m[2]: u}),
            ('Ktwo', {m[25]: 2, m[42]: v}),
            ('Khalf', {m[25]: s.Rational(1, 2), bs[3]: r})]:
        match(normalized_k, all_zero | assignment, answer[name])
    normalized_one = reduce_chart(zero, {m[25]: 1, m[1]: 0, m[3]: 0, m[7]: 1, m[26]: 0})
    assert (len(normalized_one[3]), len(normalized_one[4])) == (6, 10)
    radical_one = [m[60], m[0]*m[28], m[40]*m[28],
                   m[40]**2+m[0]*m[4]*m[40]-m[0]**2*m[44]]
    powers_one = radical_certificate(normalized_one, radical_one)
    match(normalized_one, {m[0]: h, m[28]: 0, m[4]: u, m[40]: h*w,
                            m[44]: w*(w+u), m[60]: 0}, answer['Kone0'])
    match(normalized_one, {m[0]: 0, m[28]: r, m[4]: u, m[40]: 0,
                            m[44]: v, m[60]: 0}, answer['Kone1'])
    print('Full common-image boundary: 181 coefficients -> 33 variables/75 equations; all closed branches retained: PASS', flush=True)
    print('Radical inclusion power certificates k=0 / k!=1 / k=1:', powers_zero, powers_k, powers_one, flush=True)


def normalizations():
    alpha, R, S, p, q, j = s.symbols('alpha R S p q j')
    j2, ell2 = s.symbols('j2 ell2')
    # Source b'=b+alpha*a and target c'=c+R+S*d preserve A and U0.
    U0 = s.Matrix([1+b*d, 0])
    V0 = s.Matrix([c+k*b*c*d+p+j*b+q*d+ell*b*d+j2*b*b+ell2*b*b*d,
                    k*d+k*b*d*d])
    target_jacobian = s.Matrix([[1, S], [0, 1]])
    transformed = target_jacobian*(V0+alpha*U0)
    transformed = transformed.subs(c, c-R-S*d).applyfunc(s.expand)
    expected = s.Matrix([c+k*b*c*d+(p+alpha-R)+j*b+
                         (q+(k-1)*S)*d+(ell+alpha-k*R)*b*d+j2*b*b+ell2*b*b*d,
                         k*d+k*b*d*d])
    base.zero(transformed-expected)
    assert target_jacobian*U0 == U0
    mu = s.Symbol('mu', nonzero=True)
    T = s.diag(1, mu, 1/mu)
    base.zero(T*(E(1, 0)+b*E(1, 2)/mu)*T.inv()/mu-(E(1, 0)+b*E(1, 2)))
    assert (T*(mu*E(2, 0))*T.inv())[2, 0] == 1
    print('All residual coordinate normalizations, including m8!=0 and k=1 resonance: PASS', flush=True)


def open_boundary_deformation():
    """A reusable three-direction Poisson deformation; component membership is open."""
    U, V, B = families()['O']
    point = regular.pi_matrix(U, V, B).subs({k: 2, r: 0, u: 0, t: 0})
    coefficients = [
        (-a**3, a*a*d, 0, a*b*d+a, 0, 0),
        (-2*a*a, 2*a*d, 0, a*c*d-2*a*c+b*d, a*d*d-a*d, d*d),
        (0, 0, 0, -a*c*d-d, -a*d*d, d**3)]
    parameters = s.symbols('epsilon delta rho')
    deformation = point.copy()
    for parameter, values in zip(parameters, coefficients):
        for (i, j), value in zip(engine.PAIRS, values):
            deformation[i, j] += parameter*value
            deformation[j, i] -= parameter*value
    base.zero(base.jacobi(deformation))
    global_coefficients(deformation)
    epsilon, delta, rho = parameters
    base.zero([deformation[0, 1]-(a-epsilon*a**3-2*delta*a*a),
               deformation[2, 3]-(d*d*(c+delta)+rho*d**3)])
    print('Three compatible actual Poisson directions at O(2,0,0,0), with concurrent/double pure factors: PASS', flush=True)


if __name__ == '__main__':
    normalizations()
    full_completion()
    open_boundary_deformation()
