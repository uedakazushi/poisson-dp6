"""Exhaust constant horizontal lines in the k=3 trivial conic frame.

2026-12-07 / v0.31. Python 3 + SymPy. All sixteen affine extension
coefficients and all six pure coefficients are retained. Exact ideal
equalities keep every resonance. The only smooth conic residual is one
orbit in B_x, identified by an actual Poisson degeneration.
"""
import itertools
import sympy as s

a, b, c, d = s.symbols('a b c d')
coords = (a, b, c, d)
f = a*b-1
y = s.symbols('y0:3')
Y = s.Matrix(y)
x = s.symbols('x0:8')
z = s.symbols('z0:8')
h = s.symbols('h0:6')


def zero(expr):
    assert all(s.cancel(q) == 0 for q in expr)


def pair(row):
    return (row[2]+a*row[0]+b*row[4]+a*a*row[6]+a*b*row[7],
            row[3]+b*row[1]+a*row[5]+a*b*row[6]+b*b*row[7])


def bivector(U, V, B):
    pi = s.zeros(4)
    for (i, j), val in zip(itertools.combinations(range(4), 2), (f, *U, *V, B)):
        pi[i, j], pi[j, i] = val, -val
    return pi


def jacobi(pi):
    return [s.expand(sum(pi[i, r]*s.diff(pi[j, k], coords[r])
                        + pi[j, r]*s.diff(pi[k, i], coords[r])
                        + pi[k, r]*s.diff(pi[i, j], coords[r])
                        for r in range(4)))
            for i, j, k in itertools.combinations(range(4), 3)]


def coefficients(expr, variables=coords):
    return [q for p in expr for q in s.Poly(s.expand(p), *variables).coeffs()]


def pfaffian(pi):
    return s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])


def push(pi, forward, inverse):
    J = s.Matrix(forward).jacobian(coords)
    return (J*pi*J.T).applyfunc(
        lambda val: s.cancel(val.subs(dict(zip(coords, inverse)), simultaneous=True)))


def homogeneous_quadratic(polynomial):
    return s.expand(sum(co*y[0]**(2-i-j)*y[1]**i*y[2]**j
                        for (i, j), co in s.Poly(polynomial, c, d).terms()))


def top_degree_reduction():
    coeff = s.symbols('g0:6')
    mons = (1, a, b, a*a, a*b, b*b)
    g = sum(q*m for q, m in zip(coeff, mons))
    A, kap, D, nu = s.symbols('A kappa D nu')
    U = s.Matrix([-a*c, -s.diff(g, b)*c-2*a*d])
    V = s.Matrix([b*c, s.diff(g, a)*c+2*b*d])
    H = lambda q: a*s.diff(q, a)-b*s.diff(q, b)
    zero([s.det(s.Matrix.hstack(U, V))+H(g)*c*c])
    numerator = A*c*c+kap*c*(g*c+f*d)+D*(g*c+f*d)**2-H(g)*c*c
    poly = s.Poly(s.expand(numerator), c, d)
    zero([poly.coeff_monomial(d*d)-D*f*f,
          poly.coeff_monomial(c*d)-(kap+2*D*g)*f,
          poly.coeff_monomial(c*c)-A-kap*g-D*g*g+H(g)])
    # D*f is base independent only for D=0; nondegenerate Q_2 then has kap != 0.
    shifted = g-nu*f/kap+A/kap
    zero([kap*shifted-H(shifted)-(A+kap*g-H(g)-nu*f)])
    weights = (0, 1, -1, 2, 0, -2)
    zero([H(m)-wt*m for m, wt in zip(mons, weights)])
    weight_polynomial = s.Poly(s.expand(H(g)-kap*g), a, b)
    zero([weight_polynomial.coeff_monomial(m)-(wt-kap)*q
          for m, wt, q in zip(mons, weights, coeff)])
    assert {wt for wt in weights if wt} == {-2, -1, 1, 2}
    print('All quadratic g and nondegenerate horizontal quadratic: diagonal case or weights +/-1,+/-2: PASS')


MODELS = {
    'linear': ((-a*c+d, -2*a*d), (2*b*c, -c+b*d)),
    'a1': ((-a*c, -2*a*d), (b*c, c+2*b*d)),
    'a2': ((-a*c, -2*a*d), (b*c, 2*a*c+2*b*d)),
    'diag': ((-a*c, -2*a*d), (b*c, 2*b*d)),
}

FLAT = {
    'linear': (z[3], -2*z[3], z[1], x[3], 0, x[5], 0, 0,
               -2*z[1], z[1], z[2], z[3], z[4], 0, 0, 0),
    'a1': (-z[3], z[3], 0, x[3], -z[2], x[5], 0, 0,
           -z[1], z[1], z[2], z[3], 0, 0, 0, 0),
    'a2': (-z[5]/2, z[5]/2, -z[3]/2, x[3], 0, x[5], 0, 0,
           -z[1], z[1], 0, z[3], 0, z[5], 0, 0),
    'diag': (-x[1], x[1], x[2], x[3], x[4], x[5], 0, 0,
             -z[1], z[1], 0, 0, 0, 0, 0, 0),
}


def expected_ideal(name):
    common = [h[3], h[5]]
    if name == 'linear':
        return common+[x[3], x[5], z[2], z[4], h[4]-2,
                       2*z[1]-h[1], 2*z[3]+h[2], 2*h[0]-h[1]*h[2]]
    if name == 'a1':
        return common+[x[3], x[5], z[2], h[4]-1,
                       z[1]-2*h[1], z[3]-h[2], h[0]-h[1]*h[2]]
    if name == 'a2':
        return common+[x[3], x[5], h[4]-2,
                       z[1]-h[1], z[5]-h[2], 2*h[0]-h[1]*h[2]]
    k = h[4]
    return common+[h[2]-k*x[1], 2*h[1]-k*z[1], 2*h[0]-k*x[1]*z[1],
                   (k-2)*x[2], (k+2)*x[3], (k-4)*x[4], (k+4)*x[5]]


def all_affine_extensions():
    ux, vx = pair(x)
    uz, vz = pair(z)
    B = h[0]+h[1]*c+h[2]*d+h[3]*c*c+h[4]*c*d+h[5]*d*d
    solved = {}
    for name, (U, V) in MODELS.items():
        pi = bivector((U[0]+ux, U[1]+uz), (V[0]+vx, V[1]+vz), B)
        J = jacobi(pi)
        solution = next(iter(s.linsolve(coefficients(J[:2]), x+z)))
        assert solution == FLAT[name]
        sub = dict(zip(x+z, solution))
        free = sorted(set().union(*(q.free_symbols for q in solution)), key=str)+list(h)
        residual = coefficients([q.subs(sub, simultaneous=True) for q in J[2:]])
        full = s.groebner(residual, *free, domain=s.QQ, order='grevlex')
        expected = s.groebner(expected_ideal(name), *free, domain=s.QQ, order='grevlex')
        assert list(full) == list(expected)
        solved[name] = pi.subs(sub, simultaneous=True).applyfunc(s.expand)
        print(name+': all sixteen translation and six pure coefficients, exact full ideal equality: PASS')
    return solved


def rho(t):
    return bivector((-a*c-t, -2*a*d), (b*c, 2*a*c+2*b*d+2*t), 2*c*d)


def shifts_and_degenerate_residuals(solved):
    sub = {x[3]: 0, x[5]: 0, z[2]: 0, z[4]: 0, z[1]: h[1]/2,
           z[3]: -h[2]/2, h[0]: h[1]*h[2]/2, h[3]: 0, h[4]: 2, h[5]: 0}
    linear = push(solved['linear'].subs(sub, simultaneous=True),
                  (a, b, c+h[2]/2, d+h[1]/2), (a, b, c-h[2]/2, d-h[1]/2))
    zero(linear-bivector(*MODELS['linear'], 2*c*d))
    zero([pfaffian(linear)+(a*c+d)*(c+b*d)])
    sub = {x[3]: 0, x[5]: 0, z[2]: 0, z[1]: 2*h[1], z[3]: h[2],
           h[0]: h[1]*h[2], h[3]: 0, h[4]: 1, h[5]: 0}
    a1 = push(solved['a1'].subs(sub, simultaneous=True),
              (a, b, c+h[2], d+h[1]), (a, b, c-h[2], d-h[1]))
    zero(a1-bivector(*MODELS['a1'], c*d))
    zero([pfaffian(a1)-c*(a*c+f*d)])
    sub = {x[3]: 0, x[5]: 0, z[1]: h[1], z[5]: h[2],
           h[0]: h[1]*h[2]/2, h[3]: 0, h[4]: 2, h[5]: 0}
    a2 = push(solved['a2'].subs(sub, simultaneous=True),
              (a, b, c+h[2]/2, d+h[1]/2), (a, b, c-h[2]/2, d-h[1]/2))
    zero(a2-rho(z[3]/2))
    k = h[4]
    sub = {h[2]: k*x[1], h[1]: k*z[1]/2, h[0]: k*x[1]*z[1]/2, h[3]: 0, h[5]: 0}
    diag = push(solved['diag'].subs(sub, simultaneous=True),
                (a, b, c+x[1], d+z[1]/2), (a, b, c-x[1], d-z[1]/2))
    expected = bivector((-a*c+x[2]+b*x[4], -2*a*d),
                        (b*c+x[3]+a*x[5], 2*b*d), k*c*d)
    zero(diag-expected)
    zero([pfaffian(diag)-d*(k*f*c-2*b*(x[2]+b*x[4])-2*a*(x[3]+a*x[5]))])
    wanted_jacobi = [0, 0, d*((k-2)*x[2]+b*(k-4)*x[4]),
                     d*((k+2)*x[3]+a*(k+4)*x[5])]
    zero([u-v for u, v in zip(jacobi(diag), wanted_jacobi)])
    print('All constant shifts and degenerate residuals, including every k=+/-2,+/-4 resonance: PASS')


def frame_and_component():
    t, hh = s.symbols('t h')
    pi = rho(t)
    zero(jacobi(pi))
    Phi = pfaffian(pi)
    zero([Phi-2*(a*a*c*c+f*c*d+2*t*a*c+t*b*d+t*t)])
    R = s.Matrix([[1, 0, 0], [t*b, f, 0],
                  [t*a*a*b-2*t*a, a*a*f, f*f]])
    assert s.expand(R.det()-f**3) == 0
    for var, wanted, sign in ((a, s.Matrix([pi[1, 2], pi[1, 3]]), 1),
                              (b, s.Matrix([pi[0, 2], pi[0, 3]]), -1)):
        O = R.inv()*R.diff(var)
        field = (O*Y).subs({y[0]: 1, y[1]: c, y[2]: d})
        zero([sign*f*(field[i]-zz*field[0])-wanted[i-1] for i, zz in ((1, c), (2, d))])
    F = 2*y[0]*(y[1]*y[2]+t*t*y[0]**2)
    qh = homogeneous_quadratic(Phi)
    zero([F.subs(dict(zip(y, R*Y)), simultaneous=True)/R.det()-y[0]*qh/f])
    Q = s.hessian(qh, y)/2
    zero([Q.det()+2*t*t, Q.adjugate()[0, 0]+f*f])
    U = s.Matrix([pi[0, 2], pi[0, 3]])
    V = s.Matrix([pi[1, 2], pi[1, 3]])
    assert any(s.cancel(q.subs(b, 1/a)) != 0 for q in b*U+a*V)
    # Homogeneous row degrees and primitivity for every nonzero t.
    assert [max(s.Poly(v, a, b).total_degree() for v in R.row(i)) for i in range(3)] == [0, 2, 4]
    assert s.gcd(t*b, f) == 1
    assert s.gcd(t*a*a*b-2*t*a, s.gcd(a*a*f, f*f)) == 1
    zero(push(pi, (a, b, c/t, d/t), (a, b, t*c, t*d))-rho(1))
    family = bivector((a*c, -a*d+b-c), (-b*c+c*c, b*d+c*d+hh), 2*c*d+hh)
    zero(jacobi(family))
    beta1 = bivector((a*c, -a*d+b-c), (-b*c+c*c, b*d+c*d+1), 2*c*d+1)
    zero(family.subs(hh, 1)-beta1)
    forward = (b, a, -1/c, 2*d/c)
    inverse = (b, a, -1/c, -d/(2*c))
    zero([s.cancel(v.subs(dict(zip(coords, inverse)), simultaneous=True)-q)
          for v, q in zip(forward, coords)])
    zero(-push(family.subs(hh, 0), forward, inverse)-rho(1))
    print('Surviving orbit: universal Jacobi, primitive 0/2/4 frame, exact smooth conic, and B_x degeneration in all six coefficients: PASS')


if __name__ == '__main__':
    top_degree_reduction()
    solved = all_affine_extensions()
    shifts_and_degenerate_residuals(solved)
    frame_and_component()
    print('PASS: the two constant-line k=3 inputs are exhausted; only one B_x orbit survives.')
