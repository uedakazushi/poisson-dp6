"""Exhaust constant-line tangent residuals with u=4, e=3, d=0.

2026-12-07 / v0.33. The common factorization lemma and the two basepoint
orbits are proved in the sections. All 64 global mixed coefficients,
all 16 affine translations, flatness and all ten pure coefficients are
retained. Every surviving four-parameter structure is identified with
the H_x linear determinant construction, without an orbit classification.
"""
import sympy as s
import check_product_order_two_pencil_tangent as base

a, b, c, d = base.coords
f = b-a*a
third = s.Rational(1, 3)
alpha, beta, gamma, delta = s.symbols('alpha beta gamma delta')
Y = s.Matrix([1, c, d])


def zero(values):
    assert all(s.cancel(value) == 0 for value in values)


def normal_matrices():
    r = alpha+a*beta+a*a*gamma+a*b*delta
    s0 = a*alpha+b*beta+a*b*gamma+b*b*delta
    t = alpha+a*beta+b*gamma+a*b*delta
    U = s.Matrix([[-third, 0, 0], [r, 2*third, a], [-delta*f, 0, -third]])
    V = s.Matrix([[-2*a/3, 0, 0], [s0, a/3, b], [t, 1, a/3]])
    return U, V, r, s0, t


def exhaustive_affine_connections():
    expected_free = [base.xs[i] for i in (10, 11, 18, 19, 2, 26, 27, 3,
                                        34, 35, 42, 43, 50, 51, 58, 59)]
    normal_U, normal_V, _, _, _ = normal_matrices()
    for name, m in [('contact basepoint', s.Matrix([[1, a]])),
                    ('finite conic basepoint', s.Matrix([[a, b]]))]:
        equations = list(base.U[0, :]-s.Matrix([[-third, 0, 0]]))
        equations += list(base.V[0, :]-s.Matrix([[-2*a/3, 0, 0]]))
        equations += list(m*base.U[1:3, 1:3]+f*m.diff(b)-2*m/3)
        equations += list(m*base.V[1:3, 1:3]-f*m.diff(a)-4*a*m/3)
        solution = next(iter(s.linsolve(base.coeffs(equations), base.xs)))
        free = sorted(set().union(*(value.free_symbols for value in solution)), key=str)
        assert free == expected_free
        rule = dict(zip(base.xs, solution))
        U = base.U.subs(rule, simultaneous=True)
        V = base.V.subs(rule, simultaneous=True)
        zero(U[1:3, 1:3]-s.Matrix([[2*third, a], [0, -third]]))
        zero(V[1:3, 1:3]-s.Matrix([[a/3, b], [1, a/3]]))
        flat = base.coeffs(f*(U.diff(a)+V.diff(b))+2*a*U-V+V*U-U*V)
        flat_solution = next(iter(s.linsolve(flat, free)))
        x = base.xs
        wanted = (x[43], x[50], x[42], 0, x[43], 0, x[42], 0,
                  0, -x[58], x[42], x[43], x[50], x[58], x[58], 0)
        assert flat_solution == wanted
        substitution = dict(zip(free, flat_solution))
        parameters = {x[42]: alpha, x[43]: beta, x[50]: gamma, x[58]: delta}
        zero(U.subs(substitution, simultaneous=True).subs(parameters)-normal_U)
        zero(V.subs(substitution, simultaneous=True).subs(parameters)-normal_V)
        print(name+': complete 64-coefficient system and all 16 translations reduce to four parameters: PASS')
    return normal_U, normal_V


def all_pure_coefficients_and_metric(U, V):
    assert base.f == f
    equations = base.coeffs(base.jacobi(base.bivector(U, V)), base.coords)
    variables = list(base.bs)+[alpha, beta, gamma, delta]
    assert list(base.gb(equations, variables)) == list(base.gb(list(base.bs), variables))
    pi = base.bivector(U, V, 0)
    zero(base.jacobi(pi))
    q = s.expand(s.det(s.Matrix.hstack(Y, U*Y, V*Y)))
    poly = s.Poly(q, c, d)
    Q = s.Matrix([[poly.coeff_monomial(1), poly.coeff_monomial(c)/2, poly.coeff_monomial(d)/2],
                  [poly.coeff_monomial(c)/2, poly.coeff_monomial(c*c), poly.coeff_monomial(c*d)/2],
                  [poly.coeff_monomial(d)/2, poly.coeff_monomial(c*d)/2, poly.coeff_monomial(d*d)]])
    zero(Q[1:3, 1:3]-s.Matrix([[1, a], [a, a*a]]))
    # The other basepoint representative is independent over C(a,b).
    assert s.det(s.Matrix([[1, a], [a, b]])) == f
    zero([Q.det()+delta*delta*f**4/4])
    zero([a*Q[0, 1]-Q[0, 2]+delta*f*f/2])
    assert all(s.Poly(value, a, b).total_degree() <= 3 for value in Q)
    assert s.Poly(Q[0, 0], a, b).coeff_monomial(b**3) == delta*delta
    assert Q[1, 1] == 1
    # Hence the affine matrix is primitive; its degree-three homogenization
    # has no common L factor when delta != 0 and is primitive as well.
    zero(U.T*Q+Q*U+f*Q.diff(b)-4*Q/3)
    zero(V.T*Q+Q*V-f*Q.diff(a)-8*a*Q/3)
    zero([Q.adjugate()[0, 0]])
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    zero([pf+q])
    print('Exact full pure Jacobi ideal B=0; primitive degree-three Q and det Q=-delta^2*f^4/4: PASS')
    return pi, Q, q


def frame_and_determinant_membership(U, V, pi, Q, q):
    _, _, r, s0, t = normal_matrices()
    D = s.Matrix([[1, 0, 0], [-alpha, b, -a], [-beta-a*gamma-b*delta, -a, 1]])
    R = s.Matrix([[f, 0, 0], [r, 1, a], [s0, a, b]])
    zero([D.det()-f, R.det()-f*f])
    zero(D.adjugate()-R)
    zero(f*R.diff(a)-R*(V+2*s.diff(f, a)*s.eye(3)/3))
    zero(f*R.diff(b)-R*(-U+2*s.diff(f, b)*s.eye(3)/3))
    z = R*Y
    zero([z[1]**2+gamma*z[0]*z[1]+delta*z[0]*z[2]-q])
    zero([t-r-gamma*f])
    # F=-z0(z1^2+gamma*z0*z1+delta*z0*z2) has a smooth conic
    # tangent to z0=0 exactly when delta != 0.
    H = s.Matrix([[0, gamma/2, delta/2], [gamma/2, 1, 0], [delta/2, 0, 0]])
    zero([H.det()+delta*delta/4])
    zero([(-z[0]*(z[1]**2+gamma*z[0]*z[1]+delta*z[0]*z[2]))/R.det()+q/f])
    assert (V-2*a*U)[2, 1].subs(b, a*a) == 1
    tf = lambda M: M-s.trace(M)*s.eye(3)/3
    zero(U-tf(D.diff(b)*R))
    zero(V+tf(D.diff(a)*R))
    determinant_pi = base.bivector(tf(D.diff(b)*R), -tf(D.diff(a)*R), 0)
    determinant_pi[0, 1], determinant_pi[1, 0] = D.det(), -D.det()
    zero(determinant_pi-pi)
    print('Universal rational frame, trivial projective monodromy, and exact six-coefficient H_x identification: PASS')


def main():
    U, V = exhaustive_affine_connections()
    pi, Q, q = all_pure_coefficients_and_metric(U, V)
    frame_and_determinant_membership(U, V, pi, Q, q)
    print('PASS: every constant-line u=4,e=3 structure is in the displayed H_x family; delta != 0.')


if __name__ == '__main__':
    main()
