"""All secant-source rank-two linear pencils in the smooth order-two reduction.

Exact 64-variable horizontal systems, all parameter strata, flatness and full
Jacobi equations. Variable pivots are restricted to the stated nonzero rho.
2026-12-07 / v0.26. Requires Python 3 and SymPy.
"""
import itertools
import sympy as S

a, b, c, d = S.symbols('a b c d')
coords = (a, b, c, d)
xs = S.symbols('m0:64')
bs = S.symbols('B0:10')


def gb(*args, **kwargs):
    return S.groebner(*args, domain=S.QQ, **kwargs)

mons = [c**i*d**j for i in range(4) for j in range(4-i)]
B = sum(z*q for z, q in zip(bs, mons))


def E(i, j):
    out = S.zeros(3)
    out[i, j] = 1
    return out


third = S.Rational(1, 3)
target = [S.diag(-third, 2*third, -third),
          S.diag(-third, -third, 2*third),
          E(1, 0), E(2, 0), E(1, 2), E(2, 1), -E(0, 1), -E(0, 2)]
source = [(a, 0), (0, b), (1, 0), (0, 1), (b, 0), (0, a),
          (a*a, a*b), (a*b, b*b)]
matrices = [sum((xs[8*i+j]*target[j] for j in range(8)), S.zeros(3))
            for i in range(8)]
U = sum((source[i][0]*matrices[i] for i in range(8)), S.zeros(3))
V = sum((source[i][1]*matrices[i] for i in range(8)), S.zeros(3))
ell = S.Matrix([[1, a, b]])


def coeffs(expressions, variables=(a, b)):
    return [q for p in expressions for q in S.Poly(S.expand(p), *variables).coeffs()]


def zero(expressions):
    assert all(S.cancel(q) == 0 for q in expressions)


def flat_coefficients(f, u, v):
    flat = f*(u.diff(a)+v.diff(b))-S.diff(f, a)*u-S.diff(f, b)*v+v*u-u*v
    return [S.factor(q) for q in coeffs(flat)]


def bivector(f, u, v, bb=B):
    y = S.Matrix([1, c, d])
    uu, vv = u*y, v*y
    uu = S.Matrix([uu[1]-c*uu[0], uu[2]-d*uu[0]])
    vv = S.Matrix([vv[1]-c*vv[0], vv[2]-d*vv[0]])
    P = S.zeros(4)
    for i, j, q in [(0, 1, f), (0, 2, uu[0]), (0, 3, uu[1]),
                    (1, 2, vv[0]), (1, 3, vv[1]), (2, 3, bb)]:
        P[i, j], P[j, i] = q, -q
    return P


def jacobi(P):
    return [S.expand(sum(P[i, l]*S.diff(P[j, k], coords[l])
                         +P[j, l]*S.diff(P[k, i], coords[l])
                         +P[k, l]*S.diff(P[i, j], coords[l])
                         for l in range(4)))
            for i, j, k in itertools.combinations(range(4), 3)]


def jacobi_ideal(f, u, v, extra=(), parameters=()):
    equations = coeffs(jacobi(bivector(f, u, v)), coords)
    return gb(equations+list(extra), *bs, *parameters, order='lex')


def line_solution(f):
    equations = coeffs(list(ell*V-f*ell.diff(a))+list(ell*U+f*ell.diff(b)))
    solution = next(iter(S.linsolve(equations, xs)))
    free = sorted(set().union(*(q.free_symbols for q in solution)), key=str)
    sub = dict(zip(xs, solution))
    return U.subs(sub, simultaneous=True), V.subs(sub, simultaneous=True), free


def unit_solve(equations, variables, invert):
    """Gaussian elimination over Q[parameters, invert^-1].

    The selected pivots and all produced denominators are units.  Hence this
    describes every specialization with invert != 0, not just a generic fibre.
    """
    A, rhs = S.linear_eq_to_matrix(equations, variables)
    n = A.cols
    rows = []
    for i in range(A.rows):
        row = {j: A[i, j] for j in range(n) if A[i, j]}
        if rhs[i]:
            row[n] = rhs[i]
        if row:
            rows.append(row)
    columns = set(range(n))
    pivots = []

    def unit(q):
        num, den = S.fraction(S.cancel(q))
        return all(S.expand(f-invert) == 0
                   for f, power in S.factor_list(num)[1])

    while True:
        choices = [(len(str(row[j])), len(row), i, j)
                   for i, row in enumerate(rows) for j in columns
                   if j in row and unit(row[j])]
        if not choices:
            break
        _, _, i, j = min(choices)
        row = rows.pop(i)
        pivot = row[j]
        assert unit(pivot)
        row = {k: S.cancel(q/pivot) for k, q in row.items()}
        columns.remove(j)
        pivots.append((j, row))
        updated = []
        for other in rows:
            if j in other:
                multiple = other[j]
                for k, q in row.items():
                    value = S.cancel(other.get(k, 0)-multiple*q)
                    if value:
                        other[k] = value
                    elif k in other:
                        del other[k]
            if other:
                updated.append(other)
        rows = updated
    residual = rows
    substitution = {}
    for j, row in reversed(pivots):
        substitution[variables[j]] = S.cancel(row.get(n, 0)-sum(
            q*substitution.get(variables[k], variables[k])
            for k, q in row.items() if k not in (j, n)))
    for expression in substitution.values():
        denominator = S.fraction(expression)[1]
        assert all(S.expand(f-invert) == 0
                   for f, power in S.factor_list(denominator)[1])
    free = [variables[j] for j in sorted(columns)]
    return substitution, free, len(pivots), residual


def pair_solution(f, vec, invert=None):
    u, v, free = line_solution(f)
    equations = coeffs(list(v*vec+f*vec.diff(a))+list(u*vec-f*vec.diff(b)))
    if invert is None:
        solution = next(iter(S.linsolve(equations, free)))
        sub = dict(zip(free, solution))
        remaining = sorted(set().union(*(q.free_symbols for q in solution)), key=str)
    else:
        sub, remaining, count, residual = unit_solve(equations, free, invert)
        assert not residual, residual
    u, v = u.subs(sub, simultaneous=True), v.subs(sub, simultaneous=True)
    zero(list(ell*v-f*ell.diff(a))+list(ell*u+f*ell.diff(b))
         +list(v*vec+f*vec.diff(a))+list(u*vec-f*vec.diff(b)))
    return u, v, remaining


def contains(coefficients, value):
    return any(S.cancel(q-value) == 0 for q in coefficients)



f = a*b-1
rho, z, epsilon, mu = S.symbols('rho z epsilon mu')


def remaining(u, v):
    return sorted(set().union(*(q.free_symbols for q in list(u)+list(v)))-{a, b}, key=str)


def assert_flat_substitution(u, v, variables, substitution):
    equations = [q-substitution[q] for q in substitution]
    assert gb(flat_coefficients(f, u, v), *variables) == gb(equations, *variables)
    return u.subs(substitution, simultaneous=True), v.subs(substitution, simultaneous=True)


# h=a: six actual constant representatives, obtained by target shears and
# the source (a,b)->(lambda*a,lambda^-1*b) symmetry.
ell = S.Matrix([[1, a, 0]])
for name, vec in [
        ('rho=1, v2=0', S.Matrix([1-a, 1, 0])),
        ('rho=1, v2=b', S.Matrix([1-a, 1, b])),
        ('rho=0, v2=b', S.Matrix([1, 0, b])),
        ('rho=0, v2=a+b', S.Matrix([1, 0, a+b]))]:
    u, v, variables = pair_solution(f, vec)
    assert gb(flat_coefficients(f, u, v), *variables) == gb([1], *variables)
    print('h=a, '+name+': no flat solution, PASS')

normal_U = S.Matrix([[0, a*a/2, 0], [0, -a/2, 0],
                     [-epsilon*a*a/2, a*mu, a/2]])
normal_V = S.Matrix([[0, a*b/2-1, 0], [0, b/2, 0],
                     [epsilon*(1-a*b/2), -b*mu, -b/2]])
normal_B = -mu*c*c-c*d-epsilon/2
for eps in (0, 1):
    u, v, variables = pair_solution(f, S.Matrix([1, 0, eps*a]))
    sub = {xs[13]: -xs[5], xs[37]: 0, xs[45]: 0, xs[53]: 0,
           xs[54]: -S.Rational(1, 2), xs[61]: 0}
    if eps == 0:
        sub.update({xs[17]: -xs[20]*xs[5], xs[21]: -xs[20]*xs[5]**2,
                    xs[29]: -xs[47]*xs[5]**2, xs[46]: xs[47]*xs[5], xs[55]: 0})
    else:
        sub.update({xs[j]: 0 for j in (21, 29, 3, 46)})
    u, v = assert_flat_substitution(u, v, variables, sub)
    variables = remaining(u, v)
    expected_B = normal_B.subs({epsilon: eps, mu: xs[5]})
    expected = [bs[j]-S.Poly(expected_B, c, d).coeff_monomial(mons[j])
                for j in range(10)]
    extra = [xs[20], xs[47]] if eps == 0 else []
    assert jacobi_ideal(f, u, v, parameters=variables) == gb(
        expected+extra, *bs, *variables, order='lex')
    finish = {xs[5]: mu, **{q: 0 for q in extra}}
    zero(u.subs(finish, simultaneous=True)-normal_U.subs(epsilon, eps))
    zero(v.subs(finish, simultaneous=True)-normal_V.subs(epsilon, eps))
    print('h=a, rho=0, v2='+str(eps)+'*a: complete polynomial flat/Jacobi elimination, PASS')

P = bivector(f, normal_U, normal_V, normal_B)
zero(jacobi(P))
expected_log = a*f*S.Matrix([[0, 1, 0], [0, 0, 0], [-epsilon, 0, 0]])
zero(b*normal_U+a*normal_V-expected_log)
pf = P[0, 1]*P[2, 3]-P[0, 2]*P[1, 3]+P[0, 3]*P[1, 2]
assert S.expand(pf+f*(a*c+1)*(2*mu*c*c+2*c*d+epsilon)/2) == 0
print('Universal surviving family: Jacobi, Pfaffian and C-log divisibility, PASS')

# h=a-b, rho!=0: keep rho as a parameter; no generic-only solving.
ell = S.Matrix([[1, a-b, 0]])
u, v, variables = line_solution(f)
vec = S.Matrix([1-rho*(a-b), rho, 0])
equations = coeffs(list(v*vec+f*vec.diff(a))+list(u*vec-f*vec.diff(b)))
sub, free, count, residual = unit_solve(equations, variables, rho)
assert count == 19 and len(free) == 6
assert residual and all(set(row) == {len(variables)} for row in residual)
assert any(S.cancel(row[len(variables)]/rho).is_Rational
           and S.cancel(row[len(variables)]/rho) != 0 for row in residual)
print('h=a-b, rho!=0, v2=0: unit-pivot horizontal equations imply rho/2=0, PASS')

vec = S.Matrix([1-rho*(a-b), rho, a+b])
u, v, variables = pair_solution(f, vec, invert=rho)
assert len(variables) == 4
assert contains(flat_coefficients(f, u, v), rho/2)
print('h=a-b, rho!=0, v2=a+b: a flatness coefficient equals rho/2, PASS')

# h=a-b, rho=0, nonzero coefficient of a: z remains unrestricted.
vec = S.Matrix([1, 0, a+z*b])
u, v, variables = pair_solution(f, vec, invert=S.Integer(1))
assert len(variables) == 11
sub = {xs[13]: -xs[5], xs[62]: -S.Rational(1, 2), z: -1}
sub.update({xs[j]: 0 for j in (21, 29, 37, 38, 45, 46, 53, 61)})
flat_expected = [q-sub[q] for q in sub]
assert gb(flat_coefficients(f, u, v), *variables, z) == gb(flat_expected, *variables, z)
u, v = u.subs(sub, simultaneous=True), v.subs(sub, simultaneous=True)
variables = remaining(u, v)
assert variables == [xs[5]]
assert jacobi_ideal(f, u, v, parameters=variables) == gb([1], *bs, *variables, order='lex')
print('h=a-b, rho=0, v2=a+z*b: all z covered by constant pivots; flatness z=-1, Jacobi impossible, PASS')

vec = S.Matrix([1, 0, b])
u, v, variables = pair_solution(f, vec)
assert gb(flat_coefficients(f, u, v), *variables) == gb([1], *variables)
print('h=a-b, rho=0, v2=b: no flat solution, PASS')

vec = S.Matrix([1, 0, 0])
u, v, variables = pair_solution(f, vec)
sub = {xs[13]: -xs[5], xs[21]: xs[39]*xs[5]**2,
       xs[29]: -xs[47]*xs[5]**2, xs[37]: 0, xs[38]: xs[39]*xs[5],
       xs[45]: 0, xs[46]: xs[47]*xs[5], xs[53]: 0, xs[61]: 0,
       xs[62]: -S.Rational(1, 2), xs[63]: 0}
u, v = assert_flat_substitution(u, v, variables, sub)
variables = remaining(u, v)
assert jacobi_ideal(f, u, v, parameters=variables) == gb([1], *bs, *variables, order='lex')
print('h=a-b, rho=0, v2=0: all three flat parameters excluded by full Jacobi, PASS')
