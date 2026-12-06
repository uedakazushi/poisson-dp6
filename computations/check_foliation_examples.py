"""Exact checks for the logarithmic example and an affine non-Kupka point.

The global primitivity and first-integral arguments are in the manuscript
(rem:flag-log-counterexample) and the research notes. Python 3 + SymPy.
"""
import sympy as S

a, b, c = S.symbols('a b c')
xyz = (a, b, c)
f = [b, a*c, c, S.Integer(1), -a*b-a*a*c,
     a, -b*b-a*b*c, b*c]

def grad(g):
    return S.Matrix([S.diff(g, z) for z in xyz])

def gauss(g, h):
    return (g*grad(h)-h*grad(g)).applyfunc(S.expand)

def curl(v):
    return S.Matrix([S.diff(v[2], b)-S.diff(v[1], c),
                     S.diff(v[0], c)-S.diff(v[2], a),
                     S.diff(v[1], a)-S.diff(v[0], b)])

omega = 3*gauss(f[2], f[5])-gauss(f[1], f[3])
assert omega == S.Matrix([4*c, 0, -2*a])
assert S.expand(omega.dot(curl(omega))) == 0
assert (grad(a*a/c)-a*omega/(2*c*c)).applyfunc(S.cancel) == S.zeros(3, 1)
eta = S.zeros(8)
eta[2, 5] = 3
eta[5, 2] = -3
eta[1, 3] = -1
eta[3, 1] = 1
assert eta.rank() == 4
assert omega.dot(S.Matrix([0, 0, 1])) == -2*a
assert omega.dot(S.Matrix([1, -c, 0])) == 4*c
print('Primitive logarithmic example: Gaussian rank 4; Jacobi and first integral verified.')

def unit(i, j):
    m = S.zeros(3)
    m[i, j] = 1
    return m

def action(m):
    x = m*S.Matrix([1, a, b])
    y = S.Matrix([[-b-a*c, c, 1]])*m
    return S.Matrix([x[1]-a*x[0], x[2]-b*x[0], -y[1]+c*y[2]])

A = S.diag(1, 0, -1)
N = unit(0, 1)+unit(1, 2)
origin = {a: 0, b: 0, c: 0}
assert A*N-N*A == N
assert action(A).subs(origin) == S.zeros(3, 1)
assert action(N).subs(origin) == S.zeros(3, 1)
affine = action(A).cross(action(N)).applyfunc(S.expand)
assert affine.subs(origin) == S.zeros(3, 1)
assert affine.jacobian(xyz).subs(origin) == S.zeros(3)
assert curl(affine).subs(origin) == S.zeros(3, 1)
print('Affine common fixed flag: omega = d omega = 0 (a non-Kupka point).')
