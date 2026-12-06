"""All full-rank linear horizontal lines in the remaining smooth order-two case.

Exact elimination, including parameter specializations.  Variable pivots are
restricted to units in the explicitly stated localization.  No random samples.
2026-12-07 / v0.25.  Requires Python 3 and SymPy.
"""
import itertools
import sympy as S

a, b, c, d = S.symbols('a b c d')
coords = (a, b, c, d)
r, s, t, m = S.symbols('r s t m')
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
    assert len(free) == 19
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
    assert not rows, rows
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
    return substitution, free, len(pivots)


def pair_solution(f, vec, invert=None):
    u, v, free = line_solution(f)
    equations = coeffs(list(v*vec+f*vec.diff(a))+list(u*vec-f*vec.diff(b)))
    if invert is None:
        solution = next(iter(S.linsolve(equations, free)))
        sub = dict(zip(free, solution))
        remaining = sorted(set().union(*(q.free_symbols for q in solution)), key=str)
    else:
        sub, remaining, count = unit_solve(equations, free, invert)
        assert count+len(remaining) == 19
    u, v = u.subs(sub, simultaneous=True), v.subs(sub, simultaneous=True)
    zero(list(ell*v-f*ell.diff(a))+list(ell*u+f*ell.diff(b))
         +list(v*vec+f*vec.diff(a))+list(u*vec-f*vec.diff(b)))
    return u, v, remaining


def contains(coefficients, value):
    return any(S.cancel(q-value) == 0 for q in coefficients)


vec = S.Matrix([1+r*a+s*b, -r+t*b, -s-t*a])
zero([ell.dot(vec)-1])
normal_U = S.Matrix([[a*t, -a*a*m, 1-a*b*m],
                     [a*b*t*(m+t)-t, a*m, b*(2*m+t-1)],
                     [-a*a*t*(m+t), 0, -a*(m+t)]])
normal_V = S.Matrix([[b*t, -a*b*m-1, -b*b*m],
                     [b*b*t*(m+t), -b*(m+t), 0],
                     [-a*b*t*(m+t)-t, a*(2*m+t+1), b*m]])

for name, f in [('secant', a*b-1), ('tangent', b-a*a)]:
    u, v, free = pair_solution(f, vec, invert=t)
    assert len(free) == 1 and free[0] == xs[58]
    n = free[0]
    F = flat_coefficients(f, u, v)
    if name == 'secant':
        for q in [r*s/t, r*(r*s+t*t)/(2*t), s*(r*s+t*t)/(2*t)]:
            assert contains(F, q)
        # These three equations imply r=s=0 over C when t != 0.
        sub = {r: 0, s: 0, n: t*(m+t)}
        zero(u.subs(sub, simultaneous=True)-normal_U)
        zero(v.subs(sub, simultaneous=True)-normal_V)
        reduced = {S.factor(q.subs(sub, simultaneous=True)) for q in F}
        relation = 4*m*m+4*m*t-1
        assert reduced == {S.Integer(0), relation, -relation}
    else:
        for q in [(r*t-s*s)/2, (2*n+r*t-s*s)/2,
                  (2*n*s+r*s*t-s**3+t*t)/t]:
            assert contains(F, q)
        # The first two vanish only if r*t=s^2,n=0; the last is then t.
    print(name+': t!=0 solved with 18 unit pivots, all specializations covered: PASS')

relation = 4*m*m+4*m*t-1
G = jacobi_ideal(a*b-1, normal_U, normal_V, parameters=(m, t))
expected = [bs[0]+m*t+t*t, bs[5]+1, relation]
expected += [bs[j] for j in range(10) if j not in (0, 5)]
assert G == gb(expected, *bs, m, t, order='lex')
P = bivector(a*b-1, normal_U, normal_V, -c*d-t*(m+t))
# Explicit target change (c,d)->(-d,c) and the seven parameters of type C.
forward = S.Matrix([a, b, -d, c])
J = forward.jacobian(coords)
pushed = (J*P*J.T).subs({c: d, d: -c}, simultaneous=True)
assert S.expand(pushed[2, 3]-(c*d-t*(m+t))) == 0
ellpar = -2*m-t
assert S.expand(ellpar*ellpar-t*t-1-relation) == 0
# The mixed coefficients determine the remaining fourteen-entry slice tensor.
pp, rr, xx, yy, zz = -t, t, -m-2*t, m-t, -t*(m+t)
assert S.expand(xx-(ellpar-3*rr)/2) == 0
assert S.expand(yy+(ellpar+3*rr)/2) == 0
assert S.expand(zz-rr*(ellpar-rr)/2) == 0
# Verify the tensor's symmetry and all q=s=1, p=-t,r=t coefficients directly.
weights = (1, -1, 1, -1)
for i, j in itertools.combinations(range(4), 2):
    assert S.expand(sum(weights[k]*coords[k]*S.diff(pushed[i, j], coords[k])
                        for k in range(4))-(weights[i]+weights[j])*pushed[i, j]) == 0
assert S.Poly(pushed[0, 2], *coords).coeff_monomial(c*c) == 1
assert S.Poly(pushed[0, 3], *coords).coeff_monomial(1) == -t
assert S.Poly(pushed[1, 2], *coords).coeff_monomial(1) == t
assert S.Poly(pushed[1, 3], *coords).coeff_monomial(d*d) == 1
assert S.Poly(pushed[0, 2], *coords).coeff_monomial(a*c) == xx
assert S.Poly(pushed[0, 3], *coords).coeff_monomial(a*d) == yy
print('Full Jacobi system and exact identification with the C slice: PASS')

# Secant t=0, r!=0: normalize r=1.  First s!=0, then s=0.
f = a*b-1
u, v, free = pair_solution(f, S.Matrix([1+a+s*b, -1, -s]), invert=s)
F = flat_coefficients(f, u, v)
w = S.symbols('w')
assert gb([S.fraction(q)[0] for q in F]+[w*s-1],
                 *free, s, w, order='grevlex') == gb([1], *free, s, w, order='grevlex')
u, v, free = pair_solution(f, S.Matrix([1+a, -1, 0]))
assert gb(flat_coefficients(f, u, v), *free) == gb([1], *free)
print('Secant t=0: all nonzero (r,s) excluded without a generic-fibre assumption: PASS')

u, v, free = pair_solution(f, S.Matrix([1, 0, 0]))
F = flat_coefficients(f, u, v)
flat_target = [xs[20]*xs[29], xs[20]*xs[38], xs[29]*xs[47], xs[38]*xs[47],
               (2*xs[63]+1)*xs[20], (2*xs[63]-1)*xs[29],
               (2*xs[63]-1)*xs[38], (2*xs[63]+1)*xs[47], 4*xs[63]**2-1,
               xs[39], xs[46], xs[54]-xs[63], xs[55], xs[62]]
assert gb(F, *free) == gb(flat_target, *free)
for sign in (1, -1):
    sub = {xs[39]: 0, xs[46]: 0, xs[54]: S.Rational(sign, 2),
           xs[55]: 0, xs[62]: 0, xs[63]: S.Rational(sign, 2)}
    sub.update({xs[j]: 0 for j in ([20, 47] if sign == 1 else [29, 38])})
    uu, vv = u.subs(sub, simultaneous=True), v.subs(sub, simultaneous=True)
    remaining = sorted(set().union(*(q.free_symbols for q in list(uu)+list(vv)))-{a, b}, key=str)
    expected = [bs[j] for j in range(10) if j != 5]+[bs[5]+1]+remaining
    assert jacobi_ideal(f, uu, vv, parameters=remaining) == gb(expected, *bs, *remaining, order='lex')
print('Secant t=r=s=0: the only Poisson outputs have B=-cd and degenerate residual: PASS')

# Tangent t=0: parabolic translations and weighted scaling give three cases.
f = b-a*a
u, v, free = pair_solution(f, S.Matrix([1+b, 0, -1]))
assert gb(flat_coefficients(f, u, v), *free) == gb([1], *free)
u, v, free = pair_solution(f, S.Matrix([1+a, -1, 0]))
target_flat = [xs[20]-2, xs[47]+2, xs[55]-1, 2*xs[63]-1]
assert gb(flat_coefficients(f, u, v), *free) == gb(target_flat, *free)
sub = {xs[20]: 2, xs[47]: -2, xs[55]: 1, xs[63]: S.Rational(1, 2)}
u, v = u.subs(sub, simultaneous=True), v.subs(sub, simultaneous=True)
pure = 2*d*d+2*d**3-c*c*d/2
expected = [bs[j]-S.Poly(pure, c, d).coeff_monomial(mons[j]) for j in range(10)]
assert jacobi_ideal(f, u, v) == gb(expected, *bs, order='lex')
P = bivector(f, u, v, pure)
pf = P[0, 1]*P[2, 3]-P[0, 2]*P[1, 3]+P[0, 3]*P[1, 2]
assert S.expand(pf+(a*c+b*d+1)*(a*c+2*a*d+b*d+c+2*d+1)**2/4) == 0

u, v, free = pair_solution(f, S.Matrix([1, 0, 0]))
F = flat_coefficients(f, u, v)
G = gb(F, *free)
for q in [xs[63]**2, xs[46]**2, (2*xs[39]-3)**2,
          xs[29], xs[38]-xs[63], xs[54]-xs[63], xs[55], xs[62]]:
    assert G.reduce(q)[1] == 0
# These consequences determine all closed points in the variables listed.
sub = {xs[29]: 0, xs[38]: 0, xs[39]: S.Rational(3, 2), xs[46]: 0,
       xs[54]: 0, xs[55]: 0, xs[62]: 0, xs[63]: 0}
u, v = u.subs(sub, simultaneous=True), v.subs(sub, simultaneous=True)
remaining = (xs[20], xs[47])
assert jacobi_ideal(f, u, v, parameters=remaining) == gb([1], *bs, *remaining, order='lex')
print('Tangent t=0: three geometric representatives exhausted; none has a smooth residual conic: PASS')
