"""Exact identities for trivial-monodromy conic residuals.

2026-12-07 / v0.27. Python 3 + SymPy.  This checks the identities used
in the secant-source residue exclusion and the bounded tangent-frame
reduction for both source types.  It does not solve all bounded frames
or compute the finite residue set.
"""
import sympy as s


y0, y1, y2, z = s.symbols('y0 y1 y2 z')
y = s.Matrix([y0, y1, y2])
F = y2*(2*y0*y2-y1*y1)
grad = s.Matrix([s.diff(F, t) for t in y])
e0, e1, e2 = s.eye(3).columnspace()


def residue(u, w):
    denominator = (grad.subs(dict(zip(y, u)), simultaneous=True).dot(w))
    return s.cancel(-s.det(s.Matrix.hstack(u, u.diff(z), w))/denominator)


assert residue(s.Matrix([z*z/2, z, 1]), e0) == s.Rational(1, 2)
assert residue(s.Matrix([z, 1, 0]), e2) == -1
v = s.Matrix([0, z, 1])
assert s.cancel(s.det(s.Matrix.hstack(e0, v, v.diff(z)))/(2*v[2]**2)) == -s.Rational(1, 2)
print('Tangent conic, line, and tacnode direction differentials are exact: PASS')

p, q, k10, k20, k21 = s.symbols('p q k10 k20 k21')
P = s.diag(0, p, q)
K = s.Matrix([[0, 0, 0], [k10, 0, 0], [k20, k21, 0]])
beta = s.expand(s.det(s.Matrix.hstack(y, P*y, K*y)))
wanted = p*k20*y0*y0*y1+p*k21*y0*y1*y1-q*k10*y0*y0*y2
assert s.expand(beta-wanted) == 0
assert beta.subs({p: 0, k10: 0}) == 0
assert s.expand(beta.subs({p: 1, k20: 0, k21: 0})+q*k10*y0*y0*y2) == 0
assert s.expand(beta.subs({q: p+1, k10: 0, k20: 0})-p*k21*y0*y1*y1) == 0
print('All local pole determinant identities, including the unbounded (1,q) line flag: PASS')

coeff = s.symbols('m0:8')
M = s.Matrix([[coeff[0], coeff[1], coeff[2]],
              [coeff[3], coeff[4], coeff[5]],
              [coeff[6], coeff[7], -coeff[0]-coeff[4]]])
equations = s.Poly(s.expand(grad.dot(M*y)), *y).coeffs()
solution = s.linsolve(equations, coeff)
assert solution == s.FiniteSet((0, coeff[5], 0, 0, 0, coeff[5], 0, 0))
N = s.Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
assert N**3 == s.zeros(3) and N**2 != s.zeros(3)
print('The tangent conic cubic has only a principal-nilpotent infinitesimal stabilizer: PASS')

A, B = s.symbols('A B', nonzero=True)
Q = s.Matrix([[A, 0, 0], [0, 0, B/2], [0, B/2, 0]])
ell = s.Matrix([[1, 0, 0]])
delta = (ell*Q.adjugate()*ell.T)[0]
detQ = s.factor(Q.det())
quadratic = (y.T*Q*y)[0]
H = -B**3/4
assert s.expand(delta*quadratic-detQ*y0*y0-H*y1*y2) == 0
assert s.expand(H*H+4*delta**3) == 0
assert s.cancel(detQ/H-A/B) == 0
print('Tangent-frame quadratic decomposition and Delta^2 H^2 = -4 delta^3: PASS')

profiles = set()
degree_data = []
for d in range(4):
    for e in range(4):
        for alpha in range(4):
            for beta0 in range(2):
                if d+e+alpha+2*beta0 != 3:
                    continue
                for vv in range((d+e)//2+1):
                    ww = d+e-2*vv
                    for uu in range(3*e//2+1):
                        for hh in range(3*vv+1):
                            kk = 3*vv-hh
                            if kk < 1:
                                continue
                            # Primitivity fixes the content at C, except that
                            # equal valuations permit cancellation.  k>0 then
                            # removes the possible higher-content branches.
                            if uu < 2*vv and hh != uu:
                                continue
                            if uu > 2*vv and hh != 2*vv:
                                continue
                            if uu == 2*vv and hh < 2*vv:
                                continue
                            assert vv == 1 and beta0 == 0 and ww <= 1
                            profiles.add((uu, kk, uu-hh))
                            for ll in range(3*ww+1):
                                total = 2*kk+ll
                                if total < d:
                                    continue
                                assert total <= 3*(d+e) <= 9
                                degree_data.append((d, e, kk, ll))
assert profiles == {(0, 3, 0), (1, 2, 0), (2, 1, 0), (3, 1, 1), (4, 1, 2)}
assert degree_data
print('Exactly the five necessary (ord_C detQ, ord_C Delta, m) profiles; total row degree <=9: PASS')

nn, fa, fb = s.symbols('n fa fb')
u = s.Matrix(s.symbols('u0:3'))
v = s.Matrix(s.symbols('v0:3'))
j = s.Matrix(s.symbols('j0:3'))
mixed = s.expand(s.det(s.Matrix.hstack(y, u-nn*fb*j, v+nn*fa*j)))
assert s.Poly(mixed, nn).degree() <= 1
rp, rm, m = s.symbols('rp rm m')
assert s.expand((rp+rm).subs({rp: nn, rm: -m-nn})+m) == 0
print('Fixed-frame vertical coefficient is affine in the residue and the two residual constants: PASS')

a, b, uu, vv = s.symbols('a b U V')
assert s.diff(a*b-1, a)*uu+s.diff(a*b-1, b)*vv == b*uu+a*vv
assert s.diff(b-a*a, a)*uu+s.diff(b-a*a, b)*vv == -(2*a*uu-vv)
print('C-nonlog divisibility numerators for secant and tangent sources: PASS')
print('No all-frame elimination or numerical finite-residue list is claimed.')
