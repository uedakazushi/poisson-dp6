"""Explicit residue and degree checks for the trivial conic residual.

2026-12-07 / v0.28.  Python 3 + SymPy, exact arithmetic only.
The all-gauge conclusions use the primitive-row and local-lattice proofs
in product_trivial_conic_finite.tex.  This is not all-frame elimination.
"""
import itertools
import sympy as s


n = s.symbols('n')
residues = set()
for m in range(3):
    roots = s.solve(n*(n+m)*(2*n+m), n)
    residues.update((m, int(r)) for r in roots if r.is_Integer)
assert residues == {(0, 0), (1, 0), (1, -1), (2, 0), (2, -1), (2, -2)}
assert {(m, min(nn, -m-nn)) for m, nn in residues} == {
    (0, 0), (1, -1), (2, -2), (2, -1)}
print('Primitive C-residue collision gives exactly six integral inputs: PASS')

# Enumerate every degree satisfying the proved C and L constraints for
# the two positive-m profiles.  Exchange fixes n=0 when m=1.
survivors = set()
for u, m, candidates in ((3, 1, [0]), (4, 2, [0, -1, -2])):
    k = 1
    for d, e in itertools.product(range(4), repeat=2):
        if d+e not in (2, 3) or 2*u > 3*e:
            continue
        w = d+e-2
        v_l = 3*e-2*u
        for ell in range(3*w+1):
            j = 3*w-ell
            if v_l < 2*w and j != v_l:
                continue
            if v_l > 2*w and j != 2*w:
                continue
            if v_l == 2*w and j < 2*w:
                continue
            total = 2*k+ell
            for plus in range(total+1):
                minus = total-d-plus
                if minus < 0:
                    continue
                for nn in candidates:
                    r = (0, nn, -m-nn)
                    degree = (d, plus, minus)
                    lam = tuple(-di-2*ri for di, ri in zip(degree, r))
                    if ell > 0 and len(set(lam)) == 3:
                        continue
                    proportional_l = v_l < 2*w
                    if proportional_l and len(set(lam)) != 1:
                        continue
                    if proportional_l and sum(di == 0 for di in degree) > 1:
                        # Two constant rows proportional at L are proportional
                        # everywhere, contradicting det R != 0.
                        continue
                    if u == 3:
                        # det has valuation one; distinct third residue makes
                        # ell and tau_plus proportional modulo C.
                        if d+plus < 2:
                            continue
                        if d+plus == 2 and proportional_l:
                            # Their cross product is C times a nonzero constant
                            # vector; it cannot vanish at generic L.
                            continue
                    survivors.add((u, k, m, nn, d, e, ell, d, plus, minus))
assert survivors == {
    (3, 1, 1, 0, 0, 2, 0, 0, 2, 0),
    (4, 1, 2, -1, 0, 3, 2, 0, 2, 2),
}
print('All positive-m C/L degree strata reduce to (0,2,0) and (0,2,2) rows: PASS')

y0, y1, y2, z = s.symbols('y0 y1 y2 z')
y = s.Matrix([y0, y1, y2])
e0, e1, e2 = s.eye(3).columnspace()
p, q, k10, k20, k21 = s.symbols('p q k10 k20 k21')
P = s.diag(0, p, q)
K = s.Matrix([[0, 0, 0], [k10, 0, 0], [k20, k21, 0]])
beta = s.expand(s.det(s.Matrix.hstack(y, P*y, K*y)))
assert beta == p*k20*y0**2*y1+p*k21*y0*y1**2-q*k10*y0**2*y2
assert beta.subs({p: 0, q: 1, k10: 0}) == 0
assert s.expand(beta.subs({p: 1, k20: 0, k21: 0})+q*k10*y0**2*y2) == 0
assert s.expand(beta.subs({q: p+1, k10: 0, k20: 0})-p*k21*y0*y1**2) == 0
print('Smith (0,0,1), smooth-line, and node pole determinants: PASS')

F = y0*(y1*y2+y0*y0)
grad = s.Matrix([s.diff(F, yi) for yi in y])


def residue(u, w):
    denominator = grad.subs(dict(zip(y, u)), simultaneous=True).dot(w)
    return s.cancel(-s.det(s.Matrix.hstack(u, u.diff(z), w))/denominator)


assert residue(s.Matrix([1, z, -1/z]), e2) == -1/z
assert residue(s.Matrix([0, z, 1]), e0) == 1/z
v = s.Matrix([z, 0, 1])
assert s.cancel(s.det(s.Matrix.hstack(e1, v, v.diff(z)))/(v[0]*v[2])) == 1/z
v = s.Matrix([z, 1, 0])
assert s.cancel(s.det(s.Matrix.hstack(e2, v, v.diff(z)))/(v[0]*v[1])) == -1/z
print('Both smooth components and both node-direction forms are nonzero logarithmic forms: PASS')

coeff = s.symbols('m0:8')
M = s.Matrix([[coeff[0], coeff[1], coeff[2]],
              [coeff[3], coeff[4], coeff[5]],
              [coeff[6], coeff[7], -coeff[0]-coeff[4]]])
equations = s.Poly(s.expand(grad.dot(M*y)), *y).coeffs()
assert s.linsolve(equations, coeff) == s.FiniteSet((0, 0, 0, 0, coeff[4], 0, 0, 0))
print('The conic-and-secant infinitesimal stabilizer is diag(0,n,-n): PASS')

a, b, c, d, t, kap, lam = s.symbols('a b c d t kappa lambda')
coordinates = (a, b, c, d)
f = b-a*a+t*b*b
fa, fb = s.diff(f, a), s.diff(f, b)
pi = s.zeros(4)
upper = {(0, 1): f, (0, 2): -n*fb*c, (0, 3): n*fb*d,
         (1, 2): n*fa*c, (1, 3): -n*fa*d, (2, 3): kap+lam*c*d}
for (i, j), value in upper.items():
    pi[i, j], pi[j, i] = value, -value
for i, j, k in itertools.combinations(range(4), 3):
    jac = sum(pi[i, r]*s.diff(pi[j, k], coordinates[r])
              + pi[j, r]*s.diff(pi[k, i], coordinates[r])
              + pi[k, r]*s.diff(pi[i, j], coordinates[r])
              for r in range(4))
    assert s.expand(jac) == 0
pfaffian = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
assert s.expand(pfaffian-f*(kap+lam*c*d)) == 0
source_q = s.Matrix([[0, 0, s.Rational(1, 2)],
                     [0, -1, 0], [s.Rational(1, 2), 0, t]])
assert source_q.det() == s.Rational(1, 4)
assert s.discriminant(-z*z+t, z) == 4*t
print('All four Jacobi identities and nonzero Pfaffian for the full tangent-to-secant deformation: PASS')
print('No complete solution of the four bounded frame inputs is claimed.')
