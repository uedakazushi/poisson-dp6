"""Complete positive-m frames for a trivial conic-and-secant residual.

2026-12-07 / v0.29. Python 3 + SymPy.  Exact polynomial identities,
all sixteen affine extension coefficients, and component identifications.
The two remaining m=0 frame profiles are not solved here.
"""
import itertools
import sympy as s

a, b, c, d = s.symbols('a b c d')
coords = (a, b, c, d)
f = a*b-1


def zero(expressions):
    assert all(s.cancel(q) == 0 for q in expressions)


def pi_matrix(u, v, B):
    pi = s.zeros(4)
    for (i, j), value in zip(itertools.combinations(range(4), 2),
                            (f, u[0], u[1], v[0], v[1], B)):
        pi[i, j], pi[j, i] = value, -value
    return pi


def jacobi(pi):
    return [s.expand(sum(pi[i, r]*s.diff(pi[j, k], coords[r])
                        + pi[j, r]*s.diff(pi[k, i], coords[r])
                        + pi[k, r]*s.diff(pi[i, j], coords[r])
                        for r in range(4)))
            for i, j, k in itertools.combinations(range(4), 3)]


def coeffs(expressions):
    return [q for expr in expressions for q in s.Poly(s.expand(expr), *coords).coeffs()]


def push(pi, forward, inverse):
    J = s.Matrix(forward).jacobian(coords)
    return (J*pi*J.T).applyfunc(
        lambda z: s.cancel(z.subs(dict(zip(coords, inverse)), simultaneous=True)))


def pfaffian(pi):
    return s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])


P, G = s.Function('P')(a, b), s.Function('G')(a, b)
R = s.Matrix([[1, 0, 0], [P, f, G], [0, 0, 1]])
for var in (a, b):
    omega = R.inv()*R.diff(var)+R.inv()*s.diag(0, 0, -1)*R*s.diff(f, var)/f
    wanted = s.Matrix([[0, 0, 0],
                       [s.diff(P, var)/f, s.diff(f, var)/f,
                        (f*s.diff(G, var)+G*s.diff(f, var))/f**2],
                       [0, 0, -s.diff(f, var)/f]])
    zero(omega-wanted)
print('m=1 full frame: the off-diagonal entry has exactly the claimed double-pole numerator: PASS')

kap = s.symbols('kappa', nonzero=True)
nu = s.symbols('nu')
pp = s.symbols('p0:6')
monomials = (1, a, b, a*a, a*b, b*b)
polynomial = sum(ci*mi for ci, mi in zip(pp, monomials))
weight = a*s.diff(polynomial, a)-b*s.diff(polynomial, b)
equation = s.Poly(s.expand(kap*polynomial-weight-nu*f), a, b)
zero([equation.coeff_monomial(a*a)-(kap-2)*pp[3],
      equation.coeff_monomial(a)-(kap-1)*pp[1],
      equation.coeff_monomial(b)-(kap+1)*pp[2],
      equation.coeff_monomial(b*b)-(kap+2)*pp[5],
      equation.coeff_monomial(a*b)-kap*pp[4]+nu,
      equation.coeff_monomial(1)-kap*pp[0]-nu])
for j, mono in [(1, a), (-1, b), (2, a*a), (-2, b*b)]:
    sol = next(iter(s.linsolve([co.subs(kap, j) for co in equation.coeffs()], pp)))
    got = s.expand(polynomial.subs(dict(zip(pp, sol)), simultaneous=True)-nu*f/j)
    assert s.cancel(got/mono).free_symbols <= set(pp)
    assert got != 0
print('All m=1 polynomial coefficients: only weights +/-1 and +/-2 survive the constant shift: PASS')

t, h = s.symbols('t h', nonzero=True)
for j in (1, 2):
    u = s.Matrix([-a*c, a*d])
    v = s.Matrix([b*c+j*t*a**(j-1), -b*d])
    pi = pi_matrix(u, v, j*c*d+h)
    zero(jacobi(pi))
    zero([pfaffian(pi)-(j*f*c*d+j*t*a**j*d+h*f)])
    transformed = -push(pi, (b, a, d, c), (b, a, d, c))
    expected = pi_matrix(s.Matrix([a*c, -a*d-j*t*b**(j-1)]),
                         s.Matrix([-b*c, b*d]), j*c*d+h)
    zero(transformed-expected)
    if j == 1:
        # Exactly mu_{-t,h} from eq:product-minimal-minimal-family.
        assert transformed[0, 3] == -a*d-t
    else:
        # The remaining nonzero parameters are removed by constant target
        # diagonal transformations; this is exactly beta_0 in B_x.
        ss = -2*t
        standard = push(transformed, (a, b, ss*c/h, d/ss),
                        (a, b, h*c/ss, ss*d))
        beta0 = pi_matrix(s.Matrix([a*c, -a*d+b]),
                          s.Matrix([-b*c, b*d]), 1+2*c*d)
        zero(standard-beta0)
print('Both m=1 normal families: all Jacobi coefficients and exact A_MM/B_x coordinate identifications: PASS')

x = s.symbols('x0:8')
z = s.symbols('z0:8')
hh = s.symbols('h0:6')


def field_pair(row):
    return (row[2]+a*row[0]+b*row[4]+a*a*row[6]+a*b*row[7],
            row[3]+b*row[1]+a*row[5]+a*b*row[6]+b*b*row[7])


ux, vx = field_pair(x)
uz, vz = field_pair(z)
B = hh[0]+hh[1]*c+hh[2]*d+hh[3]*c*c+hh[4]*c*d+hh[5]*d*d
pi = pi_matrix(s.Matrix([a*c+d+ux, uz]), s.Matrix([vx, -c-b*d+vz]), B)
J = jacobi(pi)
flat = next(iter(s.linsolve(coeffs(J[:2]), x+z)))
assert flat == (-z[3], 0, -z[1], z[5], -z[7], 0, -z[5], 0,
                0, z[1], -z[7], z[3], 0, z[5], 0, z[7])
sub = dict(zip(x+z, flat))
remaining = coeffs([q.subs(sub, simultaneous=True) for q in J[2:]])
variables = (z[1], z[3], z[5], z[7], *hh)
assert list(s.groebner(remaining, *variables, domain=s.QQ)) == list(
    s.groebner(hh, *variables, domain=s.QQ))
solved = pi.subs(sub, simultaneous=True).subs(dict.fromkeys(hh, 0))
k, ell = s.symbols('k ell')
normal = pi_matrix(s.Matrix([a*c+d-a*a*k-b*ell, ell*f]),
                   s.Matrix([-k*f, -c-b*d+a*k+b*b*ell]), 0)
shifted = push(solved, (a, b, c-z[3], d-z[1]),
               (a, b, c+z[3], d+z[1]))
zero(shifted.subs({z[5]: k, z[7]: ell})-normal)
zero(jacobi(normal))
print('m=2: all sixteen translations and all six quadratic pure coefficients; exact ideal is B=0: PASS')

D = s.Matrix([[1, 0, 0], [k*a, b, -1], [ell*b, -1, a]])
assert s.expand(D.det()-f) == 0
N = D.adjugate()
assert s.expand(N.det()-f*f) == 0
Y = s.Matrix(s.symbols('y0:3'))
for var, sign, index in ((a, 1, 1), (b, -1, 0)):
    connection = -D.diff(var)*D.inv()
    affine = s.Matrix([(connection*Y)[i]-Y[i]*(connection*Y)[0]/Y[0]
                       for i in (1, 2)]).subs({Y[0]: 1, Y[1]: c, Y[2]: d})
    want = s.Matrix([normal[1, 2], normal[1, 3]]) if index == 1 else s.Matrix([normal[0, 2], normal[0, 3]])
    zero(sign*f*affine-want)
F = Y[0]*(Y[1]*Y[2]-k*ell*Y[0]**2)
S = s.cancel(F.subs(dict(zip(Y, N*Y)), simultaneous=True)/N.det())
Phi = pfaffian(normal)
homogeneous_phi = s.expand(sum(co*Y[0]**(2-i-j)*Y[1]**i*Y[2]**j
                               for (i, j), co in s.Poly(Phi, c, d).terms()))
zero([S-Y[0]*homogeneous_phi/f])
Q = s.hessian(homogeneous_phi, tuple(Y))/2
assert s.factor(Q.det()) == k*ell*f**4/4
zero([Q.adjugate()[0, 0]+f*f/4])
zero([Phi.subs({c: c+a*k, d: d+b*ell}, simultaneous=True)
      -((a*c+d)*(c+b*d)-k*ell*f*f)])
print('m=2 exact adjugate linear matrix in H_x; horizontal conic is smooth exactly when k*ell != 0: PASS')
print('PASS: all positive-m frames are exhausted; the two m=0 profiles remain open.')
