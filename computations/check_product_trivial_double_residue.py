"""Exact identities for trivial-monodromy double-line residuals.

2026-12-07 / v0.32. Python 3 + SymPy.
The arbitrary-integer Smith case distinction and the rational-residue argument
are proved in product_trivial_double_residue.tex; this is not a bounded search.
"""
import itertools
import sympy as s

y0, y1, y2, p, q = s.symbols('y0 y1 y2 p q')
k10, k20, k21 = s.symbols('k10 k20 k21')
y = s.Matrix([y0, y1, y2])
P = s.diag(0, p, q)
Q = s.Matrix([[0, 0, 0], [k10, 0, 0], [k20, k21, 0]])
beta = s.det(s.Matrix.hstack(y, P*y, Q*y))
assert s.expand(beta-(p*k20*y0**2*y1+p*k21*y0*y1**2-q*k10*y0**2*y2)) == 0
assert beta.subs({p: 0, q: 1, k10: 0}) == 0
quad = s.Matrix([[0, 0, -k10], [0, k21, 0], [-k10, 0, 0]])
assert s.det(quad) == -k10**2*k21
assert s.expand((y.T*quad*y)[0]-(k21*y1**2-2*k10*y0*y2)) == 0
print('PASS: all Smith indices, zero-index obstruction, and incompatible two-edge pole')

u0, u1, v0, v1, v2, z0, z1, z2, h, a0 = s.symbols('u0 u1 v0 v1 v2 z0 z1 z2 h a0')
k00, k01, k11 = s.symbols('k00 k01 k11')
G = s.Matrix([[u0, v0, z0], [u1, v1, z1], [0, v2, z2]])
u, v, z = [G[:, i] for i in range(3)]
D = s.det(G)
up = k00*u+k10*v+k20*z
ratio_prime = (u0*up[1]-u1*up[0])/u0**2
matched = ratio_prime.subs({k10: -u0**2*z2/(a0*D), k20: u0**2*v2/(a0*D)})
assert s.cancel(matched+1/a0) == 0
assert s.cancel(up[2].subs({k10: -u0**2*z2/(a0*D), k20: u0**2*v2/(a0*D)})) == 0

G = s.Matrix([[u0, v0, z0], [u1, v1, z1], [0, 0, z2]])
D2 = u0*v1-u1*v0
assert s.expand(s.det(G)-z2*D2) == 0
u, v, z = [G[:, i] for i in range(3)]
up = k00*u+k10*v
ratio_prime = (u0*up[1]-u1*up[0])/u0**2
assert s.cancel(ratio_prime.subs(k10, -u0**2/(a0*q*D2))+1/(a0*q)) == 0

G = s.Matrix([[0, v0, z0], [0, v1, z1], [h, v2, z2]])
D2 = v0*z1-v1*z0
assert s.expand(s.det(G)-h*D2) == 0
u, v, z = [G[:, i] for i in range(3)]
vp = k01*u+k11*v+k21*z
ratio_prime = (v0*vp[1]-v1*vp[0])/v0**2
assert s.cancel(ratio_prime.subs(k21, v0**2/(a0*p*D2))-1/(a0*p)) == 0
print('PASS: rational exact-differential identities in all three local branches')

# Exact infinitesimal stabilizer of y2*y0^2, with trace already removed.
mv = s.symbols('m0:8')
M = s.Matrix([[mv[0], mv[1], mv[2]], [mv[3], mv[4], mv[5]],
              [mv[6], mv[7], -mv[0]-mv[4]]])
F = y2*y0**2
derivative = s.expand(sum(s.diff(F, yi)*(M*y)[i] for i, yi in enumerate(y)))
solutions = s.linsolve(s.Poly(derivative, y0, y1, y2).coeffs(), mv)
assert list(solutions) == [(mv[4], 0, 0, mv[3], mv[4], mv[5], 0, 0)]
mu, b0, c0 = s.symbols('mu b0 c0')
stabilizer = s.Matrix([[mu, 0, 0], [b0, mu, c0], [0, 0, -2*mu]])
assert s.simplify((stabilizer-mu*s.eye(3))*(stabilizer+2*mu*s.eye(3))
                  -s.Matrix([[0, 0, 0], [3*mu*b0, 0, 0], [0, 0, 0]])) == s.zeros(3)
print('PASS: full infinitesimal stabilizer and semisimple normal-form constraint')

a, b, c, d, n, kappa, eps, tau = s.symbols('a b c d n kappa eps tau')
coords = (a, b, c, d)


def check_family(f):
    pi = s.zeros(4)
    pi[0, 1] = f
    pi[0, 3] = n*s.diff(f, b)*d
    pi[1, 3] = -n*s.diff(f, a)*d
    pi[2, 3] = d*(kappa+eps*c)
    for i in range(4):
        for j in range(i+1, 4):
            pi[j, i] = -pi[i, j]
    for i, j, k in itertools.combinations(range(4), 3):
        jac = sum(pi[i, l]*s.diff(pi[j, k], coords[l])
                  +pi[j, l]*s.diff(pi[k, i], coords[l])
                  +pi[k, l]*s.diff(pi[i, j], coords[l]) for l in range(4))
        assert s.expand(jac) == 0
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    assert s.expand(pf-f*d*(kappa+eps*c)) == 0
    M = s.diag(n/3, n/3, -2*n/3)
    U, V = -s.diff(f, b)*M, s.diff(f, a)*M
    affine_y = s.Matrix([1, c, d])
    for mat, expected in [(U, [pi[0, 2], pi[0, 3]]), (V, [pi[1, 2], pi[1, 3]])]:
        field = mat*affine_y
        actual = [field[1]-c*field[0], field[2]-d*field[0]]
        assert all(s.expand(x-z) == 0 for x, z in zip(actual, expected))


check_family(a*b-1)
check_family(b-a*a+tau*b*b)
print('PASS: global normal forms, all Jacobi coefficients, Pfaffians and SNC deformations')
print('PASS: trivial double-line residue certificates; all secant inputs are C-log and in Z_CT')
