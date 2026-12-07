"""Exhaust all tangent-source degree-one metrics of nonzero constant determinant.

2026-12-07 / v0.33.  Python 3 + SymPy.  The five representatives are justified
geometrically in product_trivial_tangent_linear_metric.tex; their constant
target and parabolic source transformation identities are checked below.
All nonzero nu are retained by localization, with a rank certificate valid
over the whole punctured parameter line; nu=0 is solved independently.
Component memberships of the two surviving normal forms are certified in
check_product_trivial_tangent_residual.py and referenced, not duplicated here.
"""
import sympy as s
import check_product_order_two_pencil_tangent as p

a, b, c, d = p.coords
f = p.f
m, bs = p.xs, p.bs
nu, inv = s.symbols('nu inv_nu')
h, x, k = m[46], m[41], m[55]
Y = s.Matrix([1, c, d])


def normalization_identities():
    def Q(u, v):
        return s.Matrix([[0, 0, 1], [0, 1, u], [1, u, v]])
    u, v, u0, v0, eta, tau = s.symbols('u v u0 v0 eta tau')
    z, lam = s.symbols('z lambda', nonzero=True)
    G = s.Matrix([[1, tau, -tau*tau/2], [0, 1, -tau], [0, 0, 1]])
    D = s.diag(z, 1, 1/z)
    T = s.Matrix([[1, 0, (u0*u0-v0)/2], [0, 1, -u0], [0, 0, 1]])
    p.zero(G.T*Q(u, v)*G-Q(u, v-2*tau*u))
    p.zero(D.T*Q(u, v)*D-Q(u/z, v/z**2))
    p.zero(T.T*Q(u0+u, v0+v)*T-Q(u, v-2*u0*u))
    forward = s.Matrix([lam*a+tau, lam*lam*b+2*lam*tau*a+tau*tau])
    p.zero([f.subs(dict(zip((a, b), forward)), simultaneous=True)-lam*lam*f,
            forward.jacobian((a, b)).det()-lam**3])
    source_matrix = s.Matrix([[1, 0, 0], [tau, lam, 0], [tau*tau, 2*lam*tau, lam*lam]])
    assert source_matrix.det() == lam**3
    p.zero(source_matrix*s.Matrix([1, a, b])-s.Matrix([1, *forward]))
    # Residual scaling of the last coefficient distinguishes the a and b inputs.
    Db = s.diag(lam*lam, 1, lam**(-2))
    Da = s.diag(lam, 1, lam**(-1))
    p.zero(Db.T*Q(lam*lam*b, eta*lam*a)*Db-Q(b, eta*a/lam**3))
    p.zero(Da.T*Q(lam*a, nu*lam*lam*b)*Da-Q(a, nu*b))
    print('Constant target congruences, parabolic source automorphisms, residual scalings: PASS')


def same_ideal(actual, expected, variables):
    assert list(p.gb(actual, variables)) == list(p.gb(expected, variables))


def intersection(left, right, variables):
    z = s.Dummy('intersection')
    basis = p.gb([z*q for q in left]+[(1-z)*q for q in right], [z]+variables)
    return [q for q in basis if not q.has(z)]


def flat_expected(name):
    if name == 'zero_a':
        return [m[14], m[17]+s.Rational(1, 2), m[21], m[22]-h/2, m[30],
                m[38], m[44]-h, m[47], m[52], m[54], m[55], m[6], m[62]]
    if name == 'zero_b':
        return [m[14], m[22]-h/2, m[25], m[29], m[30], m[36], m[38],
                m[39]-s.Rational(1, 4), m[54], m[6], m[60], m[62], m[63]]
    if name == 'a_zero':
        return [m[17]-x+k-1, m[21], m[22]-h, m[49], m[54], 2*m[47]+h*h,
                x*x+5*x-k+6, (x+1)*h, (x+1)*k, h*(k-2), k*(k-2)]
    if name == 'a_nonzero':
        return [nu*inv-1, m[22]-h, m[36], m[39]+2*x-k+4, m[60], m[63],
                2*m[47]+h*h, (x+1)*(x+2), (x+1)*h,
                2*k+(nu-4)*(x+2)]
    assert name == 'b_zero'
    return [m[25], m[29], m[30], m[33], m[38]-s.Rational(1, 2),
            m[39], m[57], m[62], m[63]]


def horizontal_solution(name, u, v):
    Q = s.Matrix([[0, 0, 1], [0, 1, u], [1, u, v]])
    equations = p.coeffs(list(p.V.T*Q+Q*p.V-f*Q.diff(a))
                         + list(p.U.T*Q+Q*p.U+f*Q.diff(b)))
    solution = s.linsolve(equations, m)
    if name == 'b_a':
        assert solution == s.EmptySet
        print(name+': inconsistent full 64-coefficient horizontal system: PASS')
        return None
    values = next(iter(solution))
    free = sorted(set().union(*(q.free_symbols for q in values))-{nu}, key=str)
    assert len(free) == (14 if name in ('zero_a', 'zero_b') else 9)
    sub = dict(zip(m, values))
    U = p.U.subs(sub, simultaneous=True).applyfunc(s.cancel)
    V = p.V.subs(sub, simultaneous=True).applyfunc(s.cancel)
    p.zero(list(V.T*Q+Q*V-f*Q.diff(a))+list(U.T*Q+Q*U+f*Q.diff(b)))
    if name == 'a_nonzero':
        matrix, rhs = s.linear_eq_to_matrix(equations, m)
        columns = matrix.rref()[1]
        rows = matrix[:, columns].T.rref()[1]
        assert len(columns) == len(rows) == 55
        determinant = s.factor(matrix.extract(rows, columns).det(method='domain-ge'))
        assert determinant == -s.Rational(2**21, 3**8)*nu**4
        # The explicit nine-free-variable solution exists at every nu != 0.
        assert all(s.denom(value).free_symbols <= {nu} for value in values)
        assert all(len(s.Poly(s.denom(value), nu).terms()) == 1 for value in values)
        print('All nu != 0: rank 55 certified by minor -2^21*nu^4/3^8: PASS')
    flat = p.coeffs(f*(U.diff(a)+V.diff(b))+2*a*U-V+V*U-U*V)
    flat = [s.cancel(q).as_numer_denom()[0] for q in flat]
    variables = ([inv] if name == 'a_nonzero' else [])+free+([nu] if name == 'a_nonzero' else [])
    if name == 'a_nonzero':
        flat.append(nu*inv-1)
    expected = flat_expected(name)
    same_ideal(flat, expected, variables)
    print(name+': exact full flatness ideal, horizontal dimension '+str(len(free))+': PASS')
    return Q, U, V, free, expected


def verify_flat_branch_coverage():
    variables = [x, h, k]
    expected = [x*x+5*x-k+6, (x+1)*h, (x+1)*k, h*(k-2), k*(k-2)]
    union = intersection([x+2, h, k], [x+3, h, k], variables)
    union = intersection(union, [x+1, k-2], variables)
    same_ideal(expected, union, variables)
    # The nonzero-nu reduced ideal is a disjoint union of two smooth branches.
    union = intersection([x+2, h], [x+1], [x, h])
    same_ideal([(x+1)*(x+2), (x+1)*h], union, [x, h])
    print('Exact flat-ideal decompositions: three nu=0 branches and two nu!=0 branches: PASS')


def b_equations(wanted):
    return [bs[i]-s.Poly(wanted, c, d).coeff_monomial(mon)
            for i, mon in enumerate(p.monomials)]


def branch_solution(data, name, imposed, pure, parameter_equations=(), outcome='empty', normal=None):
    Q, U, V, free, flat = data
    substituted = [s.expand(q.subs(imposed, simultaneous=True))
                   for q in flat if not q.has(inv)]
    linear = [q for q in substituted if q and s.Poly(q, *free).total_degree() <= 1]
    values = next(iter(s.linsolve(linear, free)))
    sub = dict(zip(free, values))
    sub.update(imposed)
    sub = {key: s.cancel(s.sympify(value).subs(imposed, simultaneous=True))
           for key, value in sub.items()}
    U = U.subs(sub, simultaneous=True).applyfunc(s.cancel)
    V = V.subs(sub, simultaneous=True).applyfunc(s.cancel)
    p.zero(p.coeffs(f*(U.diff(a)+V.diff(b))+2*a*U-V+V*U-U*V))
    parameters = sorted((U.free_symbols | V.free_symbols)-{a, b}, key=str)
    actual = [s.cancel(q).as_numer_denom()[0] for q in p.coeffs(p.jacobi(p.bivector(U, V)), p.coords)]
    variables = list(bs)+parameters
    if name == 'a_nonzero':
        actual.append(nu*inv-1)
        variables = [inv]+variables
    expected = [1] if pure is None else b_equations(pure)+list(parameter_equations)
    if name == 'a_nonzero' and pure is not None:
        expected.append(nu*inv-1)
    same_ideal(actual, expected, variables)
    print(name+' '+str(imposed)+': exact full Jacobi ideal: PASS')
    if pure is None:
        return
    specialization = {nu: -4} if parameter_equations else {}
    U = U.subs(specialization, simultaneous=True)
    V = V.subs(specialization, simultaneous=True)
    Q = Q.subs(specialization, simultaneous=True)
    pure = pure.subs(specialization, simultaneous=True)
    phi = s.factor(f*pure-s.det(s.Matrix.hstack(Y, U*Y, V*Y)))
    if outcome == 'vertical':
        if name == 'zero_a':
            p.zero([phi-f*bs[9]*(c+2*h*d)**3])
        else:
            p.zero([phi-f*bs[9]*c**3])
    elif outcome == 'ranktwo':
        p.zero([phi])
    else:
        assert outcome in ('degree_one', 'degree_two')
        assert normal is not None
        p.zero(p.bivector(U, V, pure)-normal)
        ell = (s.Matrix([[-1, -a, 0]]) if outcome == 'degree_one' else
               s.Matrix([[1, -a-h, -2*a*a-2*a*h-2*b-h*h/2]]))
        p.zero([phi-(ell*Y)[0]*(Y.T*Q*Y)[0]])
        p.zero(ell*Q.adjugate()*ell.T)
        p.zero(ell*V-f*ell.diff(a)-2*a*ell)
        p.zero(ell*U+f*ell.diff(b)-ell)
        assert s.Poly(phi.subs(b, a*a), a, c, d) != 0
        degree = 1 if outcome == 'degree_one' else 2
        assert max(s.Poly(q, a, b).total_degree() for q in ell) == degree
        x0, x1, x2 = s.symbols('x0 x1 x2')
        homogenized = [s.cancel(x0**degree*q.subs({a:x1/x0, b:x2/x0}, simultaneous=True)) for q in ell]
        assert s.gcd_list(homogenized) in (1, -1)
        print('  primitive ell degree '+str(degree)+', tangent condition, exact horizontal row: PASS')
    print('  Pfaffian outcome '+outcome+': PASS')


def main():
    import check_product_trivial_tangent_residual as residual
    normalization_identities()
    normal_parameter, normal_forms = residual.degree_one_metric_examples()
    representatives = [('zero_a', 0, a), ('zero_b', 0, b), ('a_zero', a, 0),
                       ('a_nonzero', a, nu*b), ('b_zero', b, 0), ('b_a', b, a)]
    data = {name: horizontal_solution(name, u, v) for name, u, v in representatives}
    verify_flat_branch_coverage()
    branch_solution(data['zero_a'], 'zero_a', {},
                    bs[9]*(c+2*h*d)**3-(c+2*h*d)*d*d/8, outcome='vertical')
    branch_solution(data['zero_b'], 'zero_b', {}, None)
    branch_solution(data['a_zero'], 'a_zero', {k:0, x:-2, h:0, m[47]:0},
                    bs[9]*c**3-c*c*d/2, outcome='vertical')
    branch_solution(data['a_zero'], 'a_zero', {k:0, x:-3, h:0, m[47]:0},
                    -c*c*d, outcome='degree_one', normal=normal_forms[0])
    branch_solution(data['a_zero'], 'a_zero', {k:2, x:-1, m[47]:-h*h/2}, None)
    branch_solution(data['a_nonzero'], 'a_nonzero', {x:-2, k:0, h:0, m[47]:0},
                    nu*d*d+(nu-1)*c*c*d/2, outcome='ranktwo')
    branch_solution(data['a_nonzero'], 'a_nonzero', {x:-1, k:2-nu/2, m[47]:-h*h/2},
                    -d*(c*c+3*h*c*d+h*h*d*d-2*d), [nu+4], outcome='degree_two',
                    normal=normal_forms[1].subs(normal_parameter, h))
    branch_solution(data['b_zero'], 'b_zero', {}, None)
    print('PASS: all five Q representatives, all exceptional nu, and ell degrees 0..2 exhausted.')


if __name__ == '__main__':
    main()
