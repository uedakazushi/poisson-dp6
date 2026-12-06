"""Exact local obstruction for an order-two horizontal triple line.

2026-12-07 / v0.26. Python 3 and SymPy. The Fuchs splitting and the
pole comparison are proved in product_order_two_nonreduced.tex; this file
verifies their polynomial identities and the all-r tangent block families.
"""
import itertools
import sympy as S

y0, y1, y2, r, k, q = S.symbols('y0 y1 y2 r k q')
y = S.Matrix([y0, y1, y2])
P = S.diag(0, 1, r)
Q = S.zeros(3)
Q[1, 0] = k
assert P*Q-Q*P == Q
beta = S.det(S.Matrix.hstack(y, P*y, Q*y))
assert S.expand(beta+r*k*y0*y0*y2) == 0
z = S.symbols('z')
equations = S.Poly(z*y2**3-beta, y0, y1, y2).coeffs()
assert set(equations) == {z, r*k}
print('Triple line: flat residue identity and incompatible cubic pole coefficients: PASS')

a, b, c, d, eps = S.symbols('a b c d eps')
f = b+eps*b*b-a*a
M = S.Matrix([[b, a], [a, 1+eps*b]])
U = S.Matrix([[-r-1-(2*r+1)*eps*b, eps*a],
              [a, -r-(2*r+1)*eps*b]])
V = S.Matrix([[-(2*r+1)*a, 1+eps*b],
              [b, -(2*r+1)*a]])
zz = S.Matrix([c, d])
w = M*zz
quadratic = r*(eps*w[0]**2-w[1]**2)
pure = -(r+1)*(c*c-eps*d*d)
assert S.expand(quadratic+S.det(S.Matrix.hstack(U*zz,V*zz))-f*pure) == 0
flat = f*(U.diff(a)+V.diff(b))-f.diff(a)*U-f.diff(b)*V+V*U-U*V
assert all(S.expand(x) == 0 for x in flat)
print('Tangent determinant family: flatness and residual identity for every r: PASS')

t = S.symbols('t')
ft = b+t*t*b*b-a*a
ht = S.Matrix([1+2*t*t*b,2*a])
pt = q*(a+t*b)/r
assert S.cancel(q+2*r*t*pt-r*(ht[0]*pt.diff(a)+ht[1]*pt.diff(b))) == 0
print('Tangent triangular family: all-r deformation identity (r != 0): PASS')

kappa = S.symbols('kappa')
coords = (a, b, c, d)


def verify_jacobi(ff, u, v, bb):
    pi = S.zeros(4)
    entries = (ff, *u, *v, bb)
    for (i, j), value in zip(itertools.combinations(range(4), 2), entries):
        pi[i, j], pi[j, i] = value, -value
    for i, j, k0 in itertools.combinations(range(4), 3):
        bracket = sum(pi[i, l]*S.diff(pi[j, k0], coords[l])
                      +pi[j, l]*S.diff(pi[k0, i], coords[l])
                      +pi[k0, l]*S.diff(pi[i, j], coords[l]) for l in range(4))
        assert S.expand(bracket) == 0
    return pi


half = -S.Rational(1, 2)
Uhalf, Vhalf = U.subs(r, half), V.subs(r, half)
assert S.trace(Uhalf) == S.trace(Vhalf) == 0
determinant_pi = verify_jacobi(f, Uhalf*zz, Vhalf*zz, pure.subs(r, half)+kappa)
radial = S.Matrix([r*c, (r+1)*d])
u = -ht[0]*radial-S.Matrix([0, q*t*c/r])
v = -ht[1]*radial+S.Matrix([0, q*c/r])
u, v = u.subs(r, half), v.subs(r, half)
assert S.expand(u[0].diff(c)+u[1].diff(d)) == 0
assert S.expand(v[0].diff(c)+v[1].diff(d)) == 0
triangular_pi = verify_jacobi(ft, u, v, -t*c*d+kappa)
print('Both resonant tangent deformations with arbitrary constant vertical term: all Jacobi identities PASS')

# Exact known-component identifications; t and q are nonzero only in these
# invertible coordinate changes, not in the polynomial degenerating families.
forward = S.Matrix([1+2*t*(a+t*b), 1+2*t*(-a+t*b), c+t*d, -c+t*d])
inverse = {a:(a-b)/(4*t), b:(a+b-2)/(4*t*t), c:(c-d)/2, d:(c+d)/(2*t)}
J = forward.jacobian(coords)
pushed = (J*determinant_pi.subs(eps,t*t)*J.T/(2*t)).subs(inverse,simultaneous=True)
expected = verify_jacobi(a*b-1, S.Matrix([a*c/2+d,-a*d/2]),
                         S.Matrix([b*c/2,-c-b*d/2]),c*d/2+kappa)
assert all(S.cancel(z) == 0 for z in pushed-expected)

forward = S.Matrix([1+2*t*(a+t*b),1+2*t*(-a+t*b),c,-d/(4*q*t)])
inverse = {a:(a-b)/(4*t),b:(a+b-2)/(4*t*t),c:c,d:-4*q*t*d}
J = forward.jacobian(coords)
pushed = (J*triangular_pi*J.T/(2*t)).subs(inverse,simultaneous=True)
expected = verify_jacobi(a*b-1,S.Matrix([a*c/2,-a*d/2]),
                         S.Matrix([-b*c/2,b*d/2+c]),-c*d/2-kappa/(8*q*t*t))
assert all(S.cancel(z) == 0 for z in pushed-expected)
print('Exact coordinate identifications with D_res and B_y: all six coefficients PASS')
