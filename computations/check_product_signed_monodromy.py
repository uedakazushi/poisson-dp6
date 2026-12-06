"""Exact identities for signed Jordan conic-line monodromy.

The local holomorphic extension and convergence arguments are in the paper;
this checker verifies their finite algebraic identities, not analytic claims.
Run: python computations/check_product_signed_monodromy.py
"""
import sympy as s


def comm(a, b):
    return a*b-b*a


def E(i, j, n=3):
    m = s.zeros(n)
    m[i, j] = 1
    return m


def zero(m):
    assert all(s.cancel(x) == 0 for x in m)


rho, rho_s, n = s.symbols('rho rho_s n')
p = s.symbols('p0:4')
q = s.symbols('q0:4')
P0 = s.diag(rho+1, rho)
Q0 = E(0, 1, 2)
P1, Q1 = s.Matrix(2, 2, p), s.Matrix(2, 2, q)
zero(comm(P0, Q0)-Q0)
first = -rho_s*s.eye(2)+comm(P0, Q1)+comm(P1, Q0)
assert first[0, 0] == -rho_s-p[2]
assert first[1, 1] == -rho_s+p[2]
assert s.solve([first[0, 0], first[1, 1]], [rho_s, p[2]]) == {
    rho_s: 0, p[2]: 0}
basis = [E(i, j, 2) for i in range(2) for j in range(2)]
operator = s.Matrix.hstack(*[
    s.Matrix(n*e+comm(P0, e)).reshape(4, 1) for e in basis])
assert s.factor(operator.det()) == n**2*(n-1)*(n+1)
assert operator.subs(n, 1).nullspace() == [s.Matrix([0, 0, 1, 0])]
assert operator.subs(n, 1).T.nullspace() == [s.Matrix([0, 0, 1, 0])]
print('Rank-two local flatness kills the unique Fuchs resonance: PASS')

a, t, r, w, v = s.symbols('a t r w v', nonzero=True)
Z = s.zeros(3)
Mr = s.diag(r-s.Rational(1, 2), r, s.Rational(1, 2)-2*r)
normal_forms = [
    ('diagonal minimal', Mr, E(0, 1), Z),
    ('principal', s.diag(-s.Rational(1, 2), 0, s.Rational(1, 2)),
     E(0, 1)+E(1, 2), Z),
    ('common kernel', s.diag(-s.Rational(1, 6), s.Rational(1, 3),
                            -s.Rational(1, 6)), E(0, 1), E(2, 1)),
    ('secant Jordan', Mr.subs(r, s.Rational(1, 6))+w*E(2, 1), E(0, 1), Z),
    ('tangent Jordan', Mr.subs(r, s.Rational(1, 3))+v*E(0, 2), E(0, 1), Z),
]


def exp_nilpotent(x):
    zero(x**3)
    return s.eye(3)+x+x*x/2


for name, M, N, P in normal_forms:
    zero(comm(M, N)+N/2)
    zero(comm(M, P)+P/2)
    zero(comm(N, P))
    for source in ('secant', 'tangent'):
        if source == 'secant':
            K = 2*N/a-2*a*P
            transverse = (M+N/a-a*P)/t-N/a
            G = exp_nilpotent(-2*t*N/a)
            Gi = exp_nilpotent(2*t*N/a)
        else:
            K = 2*a*N-2*a*a*P
            transverse = (M+a*N-a*a*P)/t+P
            G = exp_nilpotent(2*t*P)
            Gi = exp_nilpotent(-2*t*P)
        H, Hi = exp_nilpotent(K), exp_nilpotent(-K)
        zero(Hi*transverse*H-(Gi*G.diff(t)+Gi*M*G/t))
print('Both C-log transverse gauge identities in all matrix normal forms: PASS')

y0, y1, y2, lam, eps, c = s.symbols('y0 y1 y2 lam eps c')
y = s.Matrix([y0, y1, y2])
Me = s.Matrix([[lam, 1, 0], [eps, lam, 0], [0, 0, -2*lam]])
Be = c*y2*(y1*y1-eps*y0*y0)
assert s.expand(sum((Me*y)[i]*s.diff(Be, y[i]) for i in range(3))) == 0
for M, eigenvalue in [(normal_forms[3][1], s.Rational(1, 6)),
                     (normal_forms[4][1], -s.Rational(1, 6))]:
    assert (M-eigenvalue*s.eye(3)).rank() == 2
    assert ((M-eigenvalue*s.eye(3))**2).rank() == 1
print('Signed Jordan residue blocks and universal triangle deformation: PASS')

# Generic symmetric conic and a line: projector and restricted discriminant.
aa, bb, cc, dd, ee, ff = s.symbols('aa bb cc dd ee ff')
l0, l1, l2 = s.symbols('l0 l1 l2', nonzero=True)
Q = s.Matrix([[aa, bb, cc], [bb, dd, ee], [cc, ee, ff]])
ell = s.Matrix([[l0, l1, l2]])
polar = Q.adjugate()*ell.T
delta = (ell*polar)[0]
numerator = polar*ell
zero(numerator*numerator-delta*numerator)
assert s.expand(s.trace(numerator)-delta) == 0
# The first two columns span ell=0; ell*change=(0,0,1).
change = s.Matrix([[1, 0, 0], [0, 1, 0], [-l0/l2, -l1/l2, 1/l2]])
assert ell*change == s.Matrix([[0, 0, 1]])
restricted = (change.T*Q*change)[:2, :2]
assert s.cancel(restricted.det()-delta/l2**2) == 0
print('Order-two conic polar projector and discriminant identity: PASS')
