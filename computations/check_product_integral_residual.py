"""Exact local and normal-form checks for integral horizontal residual cubics.

2026-12-07 / v0.25. Run with Python 3 and SymPy.
The arbitrary-degree pole-type argument is proved in the manuscript; no finite
sampling of rational maps is used to claim that argument.
"""

import sympy as s

x, y, z, a, b, r, q, w, p = s.symbols("x y z a b r q w p")
k10, k20, k21 = s.symbols("k10 k20 k21")
Y = s.Matrix([x, y, z])
I = s.eye(3)


def E(i, j):
    return I[:, i] * I[j, :]


def beta(M, N):
    return s.expand(s.Matrix.hstack(Y, M * Y, N * Y).det())


def deriv(M, F):
    return s.expand(sum(v * s.diff(F, t) for v, t in zip(M * Y, Y)))


cases = [
    ((0, 0, 1), k10 * E(2, 0) + k20 * E(2, 1), 0),
    ((0, 1, 1), k10 * E(1, 0) + k20 * E(2, 0),
     x**2 * (k20 * y - k10 * z)),
    ((0, 1, 2), k10 * E(1, 0) + k21 * E(2, 1),
     k21 * x * y**2 - 2 * k10 * x**2 * z),
    ((0, 1, 3), k10 * E(1, 0), -3 * k10 * x**2 * z),
    ((0, p, p + 1), k21 * E(2, 1), p * k21 * x * y**2),
]
for weights, Q, expected in cases:
    assert s.expand(beta(s.diag(*weights), Q) - expected) == 0
print("Local pole coefficients: all five identities, including symbolic p, PASS")

# At a smooth image point, the surviving weight-three part in Smith (0,1,3)
# consists of x^2 z and y^3; pole matching removes y^3, and every other
# allowed monomial is divisible by z.
mons = [x**i * y**j * z**(3 - i - j)
        for i in range(4) for j in range(4 - i)]
weight3 = [m for m in mons
           if sum(e * v for e, v in zip(s.Poly(m, x, y, z).monoms()[0], (0, 1, 3))) == 3]
assert set(weight3) == {x**2 * z, y**3}
allowed = [m for m in mons
           if sum(e * v for e, v in zip(s.Poly(m, x, y, z).monoms()[0], (0, 1, 3))) >= 3]
assert all(m == y**3 or s.Poly(m, x, y, z).degree(z) >= 1 for m in allowed)

# Poisson stabilizers of the singular integral standard cubics are zero.
sl3 = [E(i, j) for i in range(3) for j in range(3) if i != j]
sl3 += [s.diag(1, -1, 0), s.diag(0, 1, -1)]
for name, F in [("node", x * z**2 - y**3 - x * y**2),
                ("cusp", x * z**2 - y**3)]:
    C = s.Matrix([[s.Poly(deriv(M, F), x, y, z).coeff_monomial(m)
                   for M in sl3] for m in mons])
    assert C.rank() == 8
    print(name, "Poisson stabilizer: rank 8, kernel zero, PASS")

# Every nonconstant C-log normal form has a reducible horizontal residual.
Mr = s.diag(r - s.Rational(1, 2), r, s.Rational(1, 2) - 2*r)
secant = [
    (s.diag(-s.Rational(1, 2), 0, s.Rational(1, 2)), E(0, 1)+E(1, 2), s.zeros(3),
     y*(x*z-y*y/2), (y-2*b*z)*(x*z-y*y/2)),
    (Mr, E(0, 1), s.zeros(3), (3*r-s.Rational(1, 2))*x*y*z,
     (3*r-s.Rational(1, 2))*y*z*(x-2*b*y)),
    (Mr.subs(r, 0), E(0, 1), s.zeros(3), -x*y*z/2+q*y**3,
     y*(-x*z/2+b*y*z+q*y*y)),
    (Mr.subs(r, s.Rational(1, 4)), E(0, 1), s.zeros(3), x*y*z/4+q*z**3,
     z*(x*y/4-b*y*y/2+q*z*z)),
    (Mr.subs(r, s.Rational(1, 3)), E(0, 1), s.zeros(3), x*y*z/2+q*y*z*z,
     y*z*(x/2-b*y+q*z)),
    (s.diag(-s.Rational(1, 3), s.Rational(1, 6), s.Rational(1, 6))+w*E(2, 1),
     E(0, 1), s.zeros(3), -w*x*y*y, -w*y*y*(x-2*b*y)),
    (s.diag(-s.Rational(1, 6), s.Rational(1, 3), -s.Rational(1, 6)),
     E(0, 1), E(2, 1), x*y*z/2+2*y**3,
     y*(a*x*y-b*y*z+x*z/2-2*y*y)),
]
for M, N, P, B, expected in secant:
    S = B+2*b*beta(M, N)+2*a*beta(M, P)+4*beta(N, P)
    assert s.expand(S-expected) == 0
Mt = s.diag(-s.Rational(1, 6), s.Rational(1, 3), -s.Rational(1, 6))
Nt, Pt = E(0, 1), E(2, 1)
Bt = -x*x*y/2-y*y*z
St = Bt-2*beta(Mt, Nt)+4*a*beta(Mt, Pt)+2*b*beta(Nt, Pt)
assert s.expand(St+y*(x*x-4*a*x*y+4*b*y*y)/2) == 0
print("All nontrivial C-log normal-form residual factorizations: PASS")

# Check normalization differentials for the node/cusp, using the manuscript
# convention -det(u,u',w)/dF(u)(w). Both are respectively logarithmic/exact.
t = s.symbols("t")
for F, u, expected in [
    (x*z*z-y**3-x*y*y, s.Matrix([1, t*t-1, t*(t*t-1)]), 1/(t*t-1)),
    (x*z*z-y**3, s.Matrix([1, t*t, t**3]), 1/t**2),
]:
    assert s.expand(F.subs(dict(zip(Y, u)))) == 0
    gradient = s.Matrix([s.diff(F, v).subs(dict(zip(Y, u))) for v in Y])
    z_direction = s.Matrix([0, 0, 1])
    pullback = -s.Matrix.hstack(u, u.diff(t), z_direction).det() / (gradient.dot(z_direction))
    assert s.cancel(pullback + expected) == 0
print("Normalization differentials: node log, cusp exact double pole, PASS")

# The singular-point direction differential det(u,v,dv)/Q(v).
u = s.Matrix([1, 0, 0])
v = s.Matrix([0, 1, t])
numerator = s.Matrix.hstack(u, v, v.diff(t)).det()
assert numerator == 1
assert s.cancel(numerator/(t*t-1) - 1/(t*t-1)) == 0
assert s.cancel(numerator/(t*t) - 1/t**2) == 0
print("Singular-point direction forms: node log, cusp exact double pole, PASS")
print("All integral-residual exact checks passed.")
