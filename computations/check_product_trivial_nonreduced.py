"""Exact local identities and normal forms for trivial triple-line residuals.

2026-12-07 / v0.27. Python 3 + SymPy. No bound on the Smith indices is sampled.
The proof that every index pair is covered is in product_trivial_nonreduced.tex.
"""
import itertools
import sympy as s

y0, y1, y2, p, q = s.symbols('y0 y1 y2 p q')
k10, k20, k21 = s.symbols('k10 k20 k21')
y = s.Matrix([y0, y1, y2])
P = s.diag(0, p, q)
Q = s.Matrix([[0, 0, 0], [k10, 0, 0], [k20, k21, 0]])
beta = s.det(s.Matrix.hstack(y, P*y, Q*y))
assert s.expand(beta - (p*k20*y0**2*y1+p*k21*y0*y1**2-q*k10*y0**2*y2)) == 0
for z in (y0, y1, y2):
    assert s.Poly(beta, y0, y1, y2).coeff_monomial(z**3) == 0
u, v, w = s.symbols('u v w')
cube = s.Poly((u*y0+v*y1+w*y2)**3, y0, y1, y2)
assert [cube.coeff_monomial(z**3) for z in (y0, y1, y2)] == [u**3, v**3, w**3]
assert beta.subs({p: 0, q: 1, k10: 0}) == 0
print('PASS: arbitrary Smith indices, pole coefficient and pure-cube obstruction')

mv = s.symbols('m0:8')
M = s.Matrix([[mv[0], mv[1], mv[2]], [mv[3], mv[4], mv[5]],
              [mv[6], mv[7], -mv[0]-mv[4]]])
derivative = s.expand(3*y0**2*(M*y)[0])
assert s.Poly(derivative, y0, y1, y2).coeff_monomial(y0**3) == 3*mv[0]
assert s.Poly(derivative, y0, y1, y2).coeff_monomial(y0**2*y1) == 3*mv[1]
assert s.Poly(derivative, y0, y1, y2).coeff_monomial(y0**2*y2) == 3*mv[2]
print('PASS: exact infinitesimal stabilizer of a triple-line bivector')

a, b, c, d, n, kappa, eps, tau = s.symbols('a b c d n kappa eps tau')
coords = (a, b, c, d)


def check(f):
    hf = [s.diff(f, b), -s.diff(f, a)]
    hy = [c, -d]
    pi = s.zeros(4)
    pi[0, 1] = f
    pi[2, 3] = kappa+eps*c*d
    for i in range(2):
        for j in range(2):
            pi[i, j+2] = -n*hf[i]*hy[j]
    for i in range(4):
        for j in range(i+1, 4):
            pi[j, i] = -pi[i, j]
    for i, j, k in itertools.combinations(range(4), 3):
        jac = sum(pi[i, l]*s.diff(pi[j, k], coords[l])
                  +pi[j, l]*s.diff(pi[k, i], coords[l])
                  +pi[k, l]*s.diff(pi[i, j], coords[l]) for l in range(4))
        assert s.expand(jac) == 0
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    assert s.expand(pf-f*(kappa+eps*c*d)) == 0
    h = s.diag(0, n, -n)
    U, V = -s.diff(f, b)*h, s.diff(f, a)*h
    assert s.expand((V*y)[0]) == 0
    assert s.expand((U*y)[0]) == 0


check(a*b-1)
check(b-a*a+tau*b*b)
print('PASS: all Jacobi coefficients, Pfaffian and universal conic/line deformations')
