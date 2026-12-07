"""Constant horizontal tangent line: factorization and all odd valuations.

2026-12-07 / v0.33. Exact symbolic certificates for the common rank-one
factorization, the u=1/u=3 metric equations, all polynomial potentials,
constant normalizations, rational frame and actual T_x deformation.
The UFD and local-monodromy arguments are proved in the manuscript.
Requires SymPy and the existing global 84-basis engine.
"""
import sympy as s
import check_product as engine
import check_product_trivial_tangent_residual as base

a, b, c, d = base.coords
f = b-a*a
kappa = s.symbols('kappa', nonzero=True)


def zero(values):
    assert all(s.cancel(value) == 0 for value in values)


def coefficient_list(expressions, variables=(a, b)):
    return [co for expression in expressions for co in s.Poly(s.expand(expression), *variables).coeffs()]


def factorization_checks():
    A, B, C, eta, m1, m2 = s.symbols('A B C eta m1 m2')
    Q = s.Matrix([[A, B, C], [B, eta*m1*m1, eta*m1*m2],
                  [C, eta*m1*m2, eta*m2*m2]])
    zero([Q.det()+eta*(B*m2-C*m1)**2, Q.adjugate()[0, 0]])
    for u in (1, 3):
        for degree in (2, 3):
            possibilities = [(ss, kk, dd) for ss in range(u+1)
                             for kk in range(u+1) for dd in range(4)
                             if ss+2*kk == u and 2*ss+2*dd <= degree
                             and 2*kk <= degree+dd]
            assert possibilities == [(1, (u-1)//2, 0)]
    four = [(ss, kk, dd) for ss in range(5) for kk in range(5) for dd in range(4)
            if ss+2*kk == 4 and 2*ss+2*dd <= 3 and 2*kk <= 3+dd]
    assert four == [(0, 2, 1)]
    print('Rank-one determinant and all finite degree consequences, including both odd valuations: PASS')


def metric_equations():
    A, B, ff, theta, dA, dB = s.symbols('A B ff theta dA dB')
    alpha, beta, gamma, delta, epsilon = s.symbols('alpha beta gamma delta epsilon')
    unknowns = (alpha, beta, gamma, delta, epsilon)
    for u in (1, 3):
        if u == 3:
            Q = s.Matrix([[A, B, ff], [B, ff, 0], [ff, 0, 0]])
            dQ = s.Matrix([[dA, dB, ff*theta], [dB, ff*theta, 0], [ff*theta, 0, 0]])
            O = s.Matrix([[0, 0, 0], [alpha, beta, gamma], [delta, epsilon, -beta]])
            answer = {beta: 0, gamma: 0,
                      epsilon: (dB-B*theta)/ff-alpha,
                      delta: (dA-A*theta-2*B*alpha)/(2*ff)}
        else:
            Q = s.Matrix([[A, B, 1], [B, ff, 0], [1, 0, 0]])
            dQ = s.Matrix([[dA, dB, 0], [dB, ff*theta, 0], [0, 0, 0]])
            O = s.Matrix([[-2*theta/3, 0, 0], [alpha, beta, gamma],
                          [delta, epsilon, 2*theta/3-beta]])
            answer = {beta: theta/3, gamma: 0, alpha: (dB-epsilon)/ff,
                      delta: (dA+A*theta-2*B*(dB-epsilon)/ff)/2}
        residual = O.T*Q+Q*O+s.Rational(u, 3)*Q*theta-dQ
        assert s.linear_eq_to_matrix(list(residual), unknowns)[0].rank() == 4
        zero(residual.subs(answer, simultaneous=True))
    dH = ff*dA+ff*A*theta-2*B*dB
    zero([(dA+A*theta-2*B*dB/ff)/2-dH/(2*ff)])
    nilpotent = s.Matrix([[0, 0], [1, 0]])
    assert nilpotent*nilpotent == s.zeros(2)
    print('All metric equations for u=3 and u=1, with the unique free one-form retained: PASS')


def globality_and_potentials():
    x = s.symbols('x0:8')
    u = x[2]+a*x[0]+b*x[4]+a*a*x[6]+a*b*x[7]
    v = x[3]+b*x[1]+a*x[5]+a*b*x[6]+b*b*x[7]
    zero([s.diff(u, a)+s.diff(v, b)-x[0]-x[1]-3*a*x[6]-3*b*x[7]])
    constant_u, constant_v = s.symbols('constant_u constant_v')
    equations = coefficient_list([u-constant_u*f, v-constant_v*f])
    assert s.linsolve(equations, x+(constant_u, constant_v)) == s.FiniteSet((0,)*10)

    coeff = s.symbols('q0:6')
    monomials = (1, a, b, a*a, a*b, b*b)
    potential = sum(z*m for z, m in zip(coeff, monomials))
    E = lambda value: s.diff(value, a)+2*a*s.diff(value, b)
    p1, p2 = s.symbols('p1 p2')
    equations = coefficient_list([E(potential)+2*kappa-p2*f])
    assert s.linsolve(equations, coeff+(p2,)) == s.FiniteSet(
        (coeff[0], -2*kappa, -coeff[3], coeff[3], 0, 0, 0))
    equations = coefficient_list([E(potential)+8*kappa*kappa*a+2*p1*f])
    assert s.linsolve(equations, coeff+(p1,)) == s.FiniteSet(
        (coeff[0], 0, -coeff[3]-4*kappa*kappa, coeff[3], 0, 0, 0))
    BB, HB, BA, HA = s.symbols('BB HB BA HA')
    uy = s.Matrix([-c-BB, -d-HB/2])
    vy = s.Matrix([-2*a*c+BA, -2*a*d+HA/2])
    zero([s.det(s.Matrix.hstack(uy, vy))
          -(BA+2*a*BB)*d+(HA+2*a*HB)*c/2-(BA*HB-BB*HA)/2])
    print('Divergence, regular global one-form vanishing, and complete quadratic-potential coefficient equations: PASS')


def normal_form_and_changes():
    pi = base.bivector(f, (-c, -d+2*kappa*kappa),
                       (-2*kappa-2*a*c, -2*a*d), kappa*c*c)
    zero(base.jacobi(pi))
    Q = s.Matrix([[-4*kappa*kappa, -2*kappa*a, 1],
                  [-2*kappa*a, f, 0], [1, 0, 0]])
    yy = s.Matrix([1, c, d])
    q = (yy.T*Q*yy)[0]
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    zero([pf-kappa*q, Q.det()+f, Q.adjugate()[0, 0]])
    N = s.Matrix([[1, 0, 0], [-2*kappa*a, f, 0], [-2*kappa*kappa*b, 0, f]])
    zero([N.det()-f*f])
    U, V = None, None
    for variable, sign, wanted in ((a, 1, s.Matrix([pi[1, 2], pi[1, 3]])),
                                   (b, -1, s.Matrix([pi[0, 2], pi[0, 3]]))):
        O = N.inv()*N.diff(variable)
        M = sign*f*(O-s.trace(O)*s.eye(3)/3)
        value = M*yy
        zero([value[1]-c*value[0]-wanted[0], value[2]-d*value[0]-wanted[1]])
        if variable == a:
            V = M
        else:
            U = M
    zero([(V-2*a*U)[1, 0]+2*kappa])
    y0, y1, y2 = s.symbols('y0 y1 y2')
    Y = s.Matrix([y0, y1, y2])
    F = kappa*y0*(y1*y1+2*y0*y2)
    pulled = F.subs(dict(zip(Y, N*Y)), simultaneous=True)
    zero([pulled-kappa*f*y0*(Y.T*Q*Y)[0]])

    beta, lam, mu, AA = s.symbols('beta lam mu AA')
    BB = -2*kappa*a+beta+lam*f
    old_q = AA+2*BB*c+f*c*c+2*d
    transformed_q = old_q.subs({c: c-lam, d: d-beta*c}, simultaneous=True)
    zero([transformed_q-(AA-2*lam*BB+lam*lam*f-4*kappa*a*c+f*c*c+2*d)])
    with_mu = base.bivector(f, (-c, -d+2*kappa*kappa-mu/2),
                            (-2*kappa-2*a*c, -2*a*d-mu*a), kappa*c*c)
    zero(with_mu.subs(d, d-mu/2)-pi)
    representative = pi.subs(kappa, -s.Rational(1, 2))
    change = s.diag(1, 1, -1/(2*kappa), 1/(4*kappa*kappa))
    zero((change*pi*change.T).subs({c: -2*kappa*c, d: 4*kappa*kappa*d},
                                  simultaneous=True)-representative)
    print('Universal normal form, rational frame, tangent conic, non-logarithmic residue, and all constant normalizations: PASS')
    return representative


def translation_component(representative):
    t = s.symbols('t', nonzero=True)
    delta = base.bivector(b*b, (-2*b*c, -2*b*d), (0, 0), 2*d*d)
    family = representative+t*t*delta
    zero(base.jacobi(family))
    obj = {ij: {exponent: co for exponent, co in s.Poly(s.expand(family[ij]), *base.coords).terms() if co}
           for ij in engine.PAIRS if family[ij] != 0}
    engine.coordinates(obj)
    forward = s.Matrix([1+2*t*(a+t*b), 1+2*t*(-a+t*b), c/(2*t)-d, c/(2*t)+d])
    inverse = {a: (a-b)/(4*t), b: (a+b-2)/(4*t*t), c: t*(c+d), d: (d-c)/2}
    assert all(s.simplify(value) == 0 for value in
               forward.subs(inverse, simultaneous=True)-s.Matrix(base.coords))
    differential = forward.jacobian(base.coords)
    pushed = (differential*family*differential.T/(2*t)).subs(
        inverse, simultaneous=True).applyfunc(s.factor)
    tau = base.bivector(a*b-1, (-a*c, 1-a*d), (1+b*c, b*d), -c*d)
    zero(pushed-tau)
    print('Actual global Poisson deformation and all six coefficients of tau_x in T_x: PASS')


def main():
    factorization_checks()
    metric_equations()
    globality_and_potentials()
    representative = normal_form_and_changes()
    translation_component(representative)
    print('PASS: constant horizontal line, u=3 empty; u=1 has exactly the e=2 normal orbit in T_x.')


if __name__ == '__main__':
    main()
