"""Exact finite identities for order-two monodromy with smooth residual conic.

The local Fuchs/lattice proof is in the paper.  This script checks degree
enumeration, the full affine extension equations, and component identifications.
2026-12-07 / v0.25.  Requires Python 3 and SymPy.
"""
import itertools
import sympy as s

a, b, c, d = s.symbols('a b c d')
coords = (a, b, c, d)
f = a*b-1
half = s.Rational(1, 2)


def coeffs(p):
    return s.Poly(s.expand(p), *coords).coeffs()


def bivector(uu, vv, BB, aa=f):
    out = s.zeros(4)
    for i, j, z in [(0, 1, aa), (0, 2, uu[0]), (0, 3, uu[1]),
                    (1, 2, vv[0]), (1, 3, vv[1]), (2, 3, BB)]:
        out[i, j] = z
        out[j, i] = -z
    return out


def jacobi(p):
    return [s.expand(sum(p[i, l]*s.diff(p[j, k], coords[l])
                        +p[j, l]*s.diff(p[k, i], coords[l])
                        +p[k, l]*s.diff(p[i, j], coords[l])
                        for l in range(4)))
            for i, j, k in itertools.combinations(range(4), 3)]


def zero(m):
    assert all(s.cancel(z) == 0 for z in m)


def field_pair(x):
    return (x[2]+a*x[0]+b*x[4]+a*a*x[6]+a*b*x[7],
            x[3]+b*x[1]+a*x[5]+a*b*x[6]+b*b*x[7])


y0, y1, y2, rr, kk = s.symbols('y0 y1 y2 rr kk')
y = s.Matrix([y0, y1, y2])
E10 = s.zeros(3)
E10[1, 0] = kk
assert s.det(s.Matrix.hstack(y, s.diag(0, 1, rr)*y, E10*y)) == -rr*kk*y0*y0*y2
degrees = []
for dd, ee, alpha, beta in itertools.product(range(4), repeat=4):
    if dd+ee+alpha+2*beta != 3 or beta != 0 or ee < 2:
        continue
    degrees.append((dd, ee, alpha, beta))
assert set(degrees) == {(0, 2, 1, 0), (0, 3, 0, 0), (1, 2, 0, 0)}
for dd, ee, alpha, beta in degrees:
    assert 2*(dd+ee-2) <= 2
    assert alpha-1+(3*ee-6)-2*(dd+ee-2) == -3*dd
assert [s.Rational(j, 2) for j in range(1, 10, 2)
        if 2*(2+j) <= 9] == [half]
print('Nonlogarithmic C: polar coefficient, all factor degrees, and cube weights: PASS')

x = s.symbols('x0:8')
z = s.symbols('z0:8')
h1, h2, h0 = s.symbols('h1 h2 h0')
ux, vx = field_pair(x)
uz, vz = field_pair(z)
normal = {
    'D': (s.Matrix([a*c/2+d, -a*d/2]),
          s.Matrix([b*c/2, -c-b*d/2]), c*d/2),
    'W1': (s.Matrix([a*c/2, -a*d/2]),
           s.Matrix([-b*c/2, b*d/2+c]), -c*d/2),
    'W2': (s.Matrix([a*c/2, -a*d/2]),
           s.Matrix([-b*c/2, b*d/2+2*a*c]), -c*d),
}

for kind, (u, v, B2) in normal.items():
    P = bivector(u+s.Matrix([ux, uz]), v+s.Matrix([vx, vz]),
                 B2+h1*c+h2*d+h0)
    J = jacobi(P)
    flat = s.linsolve([q for p in J[:2] for q in coeffs(p)], x+z)
    assert len(flat) == 1
    sol = next(iter(flat))
    sub = dict(zip(x+z, sol))
    residual = [s.expand(p.subs(sub, simultaneous=True)) for p in J[2:]]
    equations = [q for p in residual for q in coeffs(p)]
    if kind == 'D':
        target = [h1+z[1], h2+z[3]/2]
        free = (z[1], z[3], h1, h2)
        assert set().union(*(p.free_symbols for p in sol)) == {z[1], z[3]}
    elif kind == 'W1':
        target = [h1+z[1], h2+z[3]/2, z[0]+z[1]]
        free = (z[0], z[1], z[3], z[5], h1, h2)
        assert set().union(*(p.free_symbols for p in sol)) == {z[0], z[1], z[3], z[5]}
    else:
        target = [h1+2*z[1], h2+z[5]/2, z[6]]
        free = (z[1], z[5], z[6], h1, h2)
        assert set().union(*(p.free_symbols for p in sol)) == {z[1], z[5], z[6]}
    assert s.groebner(equations, *free, domain=s.QQ) == s.groebner(target, *free, domain=s.QQ)
    print(kind+': all 16 affine extension coefficients and exact residual ideal: PASS')

k, h = s.symbols('k h')
u = s.Matrix([a*c/2+k*a*a/2, -a*d/2])
v = s.Matrix([-b*c/2+k*(a*b/2-1), b*d/2+c+k*a])
chi = bivector(u, v, -c*d/2+h)
zero(jacobi(chi))
pf = s.expand(f*(-c*d/2+h)-s.det(s.Matrix.hstack(u, v)))
Y = s.symbols('Y')
qh = s.Poly(pf, c, d).homogenize(Y).as_expr()
Q = s.hessian(qh, (Y, c, d))/2
assert s.factor(Q.det()) == -h*f**3/16
assert s.factor(Q.adjugate()[0, 0]) == -f**2/16
zero(Q.adjugate()[:, 0]/Q.adjugate()[0, 0]-s.Matrix([1, -k*a, 0]))
print('Moving affine centre, horizontal conic determinant, and full Jacobi: PASS')

# Push the factor-swapped beta_1 by the diagonal target swap stated in the paper.
t = s.symbols('t', nonzero=True)
beta_swapped = bivector(
    s.Matrix([-a*c, a*d-a*a]),
    s.Matrix([b*c+a-d, -b*d-a*b-1]), c*d-1, 1+2*a*b)
zero(jacobi(beta_swapped))
forward = s.Matrix([t*a, -2*b/t, -k*t*d, -k*t*t*c])
inverse = {a: a/t, b: -b*t/2, c: -d/(k*t*t), d: -c/(k*t)}
J = forward.jacobian(coords)
pushed = ((J*beta_swapped*J.T)/2).subs(inverse, simultaneous=True)
zero(pushed-chi.subs(h, k*k*t**3/2))
print('Generic affine family is precisely the open B_y orbit: PASS')

# W_2+h is the tau image of the existing zero-edge family (n).
zeta = bivector(normal['W2'][0], normal['W2'][1], -c*d+h)
zero(jacobi(zeta))
swap = s.Matrix([a, b, d, c]).jacobian(coords)
swapped = (swap*zeta*swap.T).subs({c: d, d: c}, simultaneous=True)
expected = bivector(s.Matrix([-a*c/2, a*d/2]),
                    s.Matrix([b*c/2+2*a*d, -b*d/2]), c*d-h)
zero(swapped-expected)
print('W_2+h has the exact tau(n) coefficients (e=-2,z=-h), hence lies in C: PASS')
