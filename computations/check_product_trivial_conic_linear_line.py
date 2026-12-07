"""Exhaust the final trivial conic frame profile (1,2,1;1,3,3).

2026-12-07 / v0.31. Python 3 + SymPy. The residue argument in the paper
reduces both tangent ratios to a^j and b^j, j=1,2. This file verifies the
complete ensuing linear systems, the universal determinant obstruction,
all coefficients of the surviving family, and its exact identification
with the previously certified J family. No parameter is specialized to
infer an exhaustive result.
"""
import itertools
import sympy as s
import check_product_semisimple_open as semisimple

a, b, c, d, parameter = s.symbols('a b c d parameter')
coords = (a, b, c, d)
f = a*b-1
y = s.symbols('y0:3')
Y = s.Matrix(y)


def zero(values):
    assert all(s.cancel(value) == 0 for value in values)


def coefficients(values, variables=(a, b)):
    return [co for value in values for co in s.Poly(s.expand(value), *variables).coeffs()]


def det_rows(*rows):
    return rows[0].col_join(rows[1]).col_join(rows[2]).det()


def finite_linear_systems():
    # The Laurent bound uses both tangent rows and does not assume no basepoint.
    for support in ({-1}, {1}, {-1, 0}, {0, 1}, {-1, 1}, {-1, 0, 1}):
        allowed = [j for j in range(1, 8)
                   if all(-3 <= exponent+sign*j <= 3
                          for exponent in support for sign in (-1, 1))]
        assert allowed == [1, 2]

    E0, E1, E2, K = s.symbols('E0 E1 E2 K')
    u0, u2, v0, v1, v2, w0 = s.symbols('u0 u2 v0 v1 v2 w0')
    ell = E0+a*E1+b*E2
    plus = u0+a*K+b*u2
    minus = v0+a*v1+b*v2
    unknown = (u0, u2, v0, v1, v2, w0)
    eq = coefficients([b*plus+a*minus+ell-f*w0])
    assert s.linsolve(eq, unknown) == s.FiniteSet((-E2, 0, -E1, 0, -E0-K, -E0))

    unknown = s.symbols('v0:9')
    plus = unknown[0]+a*unknown[1]+b*unknown[2]
    minus = unknown[3]+a*unknown[4]+b*unknown[5]
    w = unknown[6]+a*unknown[7]+b*unknown[8]
    eq = coefficients([b*b*plus+a*a*minus+(a*b+1)*ell-f*w])
    wanted = (0, -2*E2, 0, 0, 0, -2*E1, 0, -E1, -E2, 0)
    assert s.linsolve(eq, unknown+(E0,)) == s.FiniteSet(wanted)
    print('Both full linear systems: j=1 has exactly one free row; j=2 forces E0=0: PASS')

    E = [s.Matrix([s.symbols('e_'+str(i)+'_0:3')]) for i in range(3)]
    Krow = s.Matrix([s.symbols('k0:3')])
    ell = E[0]+a*E[1]+b*E[2]
    plus = -E[2]+a*Krow
    minus = -E[1]-b*(E[0]+Krow)
    determinant = f*(det_rows(*E)-a*det_rows(E[0], E[1], Krow)
                     - b*det_rows(E[0], E[2], Krow))
    zero([det_rows(ell, plus, minus)-determinant])
    # Equality to eta*f forces the constant coefficient det(E0,E1,E2)=eta.
    assert s.expand(determinant/f).coeff(a, 0).coeff(b, 0) == det_rows(*E)
    print('Universal determinant identity for all twelve independent row coefficients: PASS')


def bivector(U, V, pure):
    yy = s.Matrix([1, c, d])
    uy, vy = U*yy, V*yy
    terms = (f, uy[1]-c*uy[0], uy[2]-d*uy[0],
             vy[1]-c*vy[0], vy[2]-d*vy[0], pure)
    pi = s.zeros(4)
    for (i, j), value in zip(itertools.combinations(range(4), 2), terms):
        pi[i, j], pi[j, i] = value, -value
    return pi


def jacobi(pi):
    return [s.expand(sum(pi[i, r]*s.diff(pi[j, k], coords[r])
                         + pi[j, r]*s.diff(pi[k, i], coords[r])
                         + pi[k, r]*s.diff(pi[i, j], coords[r])
                         for r in range(4)))
            for i, j, k in itertools.combinations(range(4), 3)]


def homogeneous_source(value, degree):
    L, A, B = s.symbols('L A B')
    return s.expand(sum(co*L**(degree-i-j)*A**i*B**j
                        for (i, j), co in s.Poly(value, a, b).terms()))


def surviving_family():
    t = parameter
    T = t*(t+1)
    ell = s.Matrix([[1, a, b]])
    plus = s.Matrix([[t*a, 0, -1]])
    minus = s.Matrix([[-(1+t)*b, -1, 0]])
    R = ell.col_join(a*ell+f*plus).col_join(b*ell+f*minus)
    zero([R.det()-f**3])
    U = s.Matrix([[-a*(t+1), 0, 1],
                  [a*b*T+t+2, a, -b*t],
                  [-a*a*T, 0, a*t]])
    V = s.Matrix([[-b*t, -1, 0],
                  [b*b*T, b*(t+1), 0],
                  [-a*b*T+t-1, -a*(t+1), -b]])
    for variable, sign, wanted in ((b, -1, U), (a, 1, V)):
        matrix = sign*f*R.inv()*R.diff(variable)
        matrix -= s.trace(matrix)*s.eye(3)/3
        zero(matrix-wanted)

    # Exact membership in all eight source projective vector-field pairs.
    source = ((a, 0), (0, b), (1, 0), (0, 1),
              (b, 0), (0, a), (a*a, a*b), (a*b, b*b))
    monomials = (a, b, 1, 1, b, a, a*a, a*b)
    matrices = []
    for i, monomial in enumerate(monomials):
        current = V if i in (1, 3, 5) else U
        matrices.append(current.applyfunc(lambda v: s.Poly(v, a, b).coeff_monomial(monomial)))
    zero(U-sum((co[0]*M for co, M in zip(source, matrices)), s.zeros(3)))
    zero(V-sum((co[1]*M for co, M in zip(source, matrices)), s.zeros(3)))
    zero([s.trace(M) for M in matrices])

    q = (plus*Y)[0]*(minus*Y)[0]-(ell*Y)[0]*y[0]
    Q = s.hessian(q, y)/2
    zero([Q.det()-s.Rational(1, 4),
          (ell*Q.adjugate()*ell.T)[0]+f*f/4,
          (R*Y)[1]*(R*Y)[2]-(R*Y)[0]**2-f*f*q])
    B = -c*d-T
    beta = s.det(s.Matrix.hstack(Y, U*Y, V*Y))
    bh = -y[0]*y[1]*y[2]-T*y[0]**3
    zero([beta-2*(ell*Y)[0]*q-f*bh])
    # Nondegeneracy of Q even on f=0 ensures f does not divide ell*q.
    assert Q.det().subs(b, 1/a).cancel() == s.Rational(1, 4)

    pi = bivector(U, V, B)
    zero(jacobi(pi))
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    zero([pf+2*(ell*Y)[0].subs(dict(zip(y, (1, c, d))))
          *q.subs(dict(zip(y, (1, c, d))))])
    # A fixed matrix entry certifies non-logarithmic behavior for every t.
    assert (b*U+a*V)[0, 1] == -a
    print('Universal frame, all global mixed coefficients, pure uniqueness, and all Jacobi identities: PASS')

    L, A, Bsource = s.symbols('L A B')
    plus_h = R.row(1).applyfunc(lambda v: homogeneous_source(v, 3))
    minus_h = R.row(2).applyfunc(lambda v: homogeneous_source(v, 3))
    assert plus_h[2] == L**3 and minus_h[1] == L**3
    zero([plus_h[0].subs(L, 0)-t*A*A*Bsource,
          minus_h[0].subs(L, 0)+(t+1)*A*Bsource*Bsource])
    for value, wanted in ((0, [1, 2, 3]), (-1, [1, 3, 2])):
        specialized = R.subs(t, value)
        degrees = [max(s.Poly(v, a, b).total_degree() for v in specialized.row(i))
                   for i in range(3)]
        assert degrees == wanted
        for i, degree in enumerate(degrees):
            entries = [homogeneous_source(v, degree) for v in specialized.row(i)]
            assert s.gcd(s.gcd(entries[0], entries[1]), entries[2]) == 1
    zero([s.Poly(q, a, b).coeff_monomial(a*b)+T*y[0]**2])
    print('Primitive 1/3/3 rows for t(t+1) != 0, and both exact degree-drop boundary points: PASS')

    forward, inverse = (a, b, -d, c), (a, b, d, -c)
    differential = s.Matrix(forward).jacobian(coords)
    pushed = (differential*pi*differential.T).applyfunc(
        lambda v: s.expand(v.subs(dict(zip(coords, inverse)), simultaneous=True)))
    expected = semisimple.family(3, 1-t)
    for i, j in itertools.combinations(range(4), 2):
        value = sum(co*s.prod(v**e for v, e in zip(coords, exponent))
                    for exponent, co in expected.get((i, j), {}).items())
        zero([pushed[i, j]-value])
    print('All six coefficients equal the certified J family, parameter r=1-t: PASS')


def main():
    finite_linear_systems()
    surviving_family()
    print('PASS: the final 1/3/3 input is exhausted and every surviving point belongs to J.')


if __name__ == '__main__':
    main()
