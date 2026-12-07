"""Exhaust tangent-source (u,e,d)=(0,2,1), without generic specialization.

2026-12-07 / v0.34. The common reduction retains all 64 mixed and all
10 second-pure coefficients. Exact full Jacobi ideals give one rank-three
row family; both contact-row branches have smaller degree or zero
Pfaffian. A rational horizontal frame realizes every member of the family.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product as engine
import check_product_order_two_pencil_tangent as base
import check_product_trivial_tangent_quadratic_metric as common

a, b, c, d = base.coords
f = base.f
Y = common.Y
y0, y1, y2 = Y
m = base.xs
zero = common.zero
half = s.Rational(1, 2)


def expected_ideal(name):
    if name == 'rank3':
        zeros = [33, 34, 36, 38, 43, 45, 54, 57, 58, 60, 62, 63]
        return ([m[j] for j in zeros] + [m[20]+2*m[46], m[29]-half,
                m[39]+1, m[41]+1, m[47]+2*m[46]**2, m[55]-1])
    x, alpha, gamma, eta = m[41], m[5], m[45], m[29]
    zeros = [3, 11, 18, 20, 46, 47, 49, 51, 53, 54, 55, 61]
    return ([m[j] for j in zeros] + [m[13]+(x+1)*alpha/2,
            m[17]-(x-5)/4, m[19]+(3*x+5)*alpha/2,
            m[21]-(1-x)*gamma/12, m[27]-(x+5)*gamma/6,
            m[43]+(7*x+15)*alpha/2,
            (x+3)*(x+5), (x+3)*eta])


def poisson_ideal(name):
    U, V, pure, Q, free = common.linear_factor_system(0, name)
    indices = ([20, 29, 33, 34, 36, 38, 39, 41, 43, 45, 46, 47, 54, 55, 57, 58, 60, 62, 63]
               if name == 'rank3' else
               [11, 13, 17, 18, 19, 20, 21, 27, 29, 3, 41, 43, 45, 46, 47, 49, 5, 51, 53, 54, 55, 61])
    assert free == [m[j] for j in indices]
    pure = s.expand(pure.subs({y0: 1, y1: c, y2: d}, simultaneous=True))
    equations = base.coeffs(base.jacobi(base.bivector(U, V, pure)), base.coords)
    wanted = expected_ideal(name)
    assert common.short_gb(equations, free) == list(base.gb(wanted, free))
    print(name+': exact full Jacobi ideal, all mixed and pure coefficients retained: PASS')
    return U, V, pure, Q, free


def substitute(data, rule):
    U, V, pure, Q, free = data
    assert set(rule) == set(free)
    return (U.subs(rule, simultaneous=True).applyfunc(s.expand),
            V.subs(rule, simultaneous=True).applyfunc(s.expand),
            s.expand(pure.subs(rule, simultaneous=True)),
            Q.subs(rule, simultaneous=True).applyfunc(s.expand))


def contact_branches(data):
    alpha, gamma, eta = s.symbols('alpha gamma eta')
    for x in (-3, -5):
        rule = dict.fromkeys(data[4], 0)
        rule.update({m[41]: x, m[5]: alpha, m[45]: gamma,
                     m[29]: eta if x == -3 else 0,
                     m[13]: -s.Rational(x+1, 2)*alpha,
                     m[17]: s.Rational(x-5, 4),
                     m[19]: -s.Rational(3*x+5, 2)*alpha,
                     m[21]: s.Rational(1-x, 12)*gamma,
                     m[27]: s.Rational(x+5, 6)*gamma,
                     m[43]: -s.Rational(7*x+15, 2)*alpha})
        zero([q.subs(rule, simultaneous=True) for q in expected_ideal('contact')])
        U, V, pure, Q = substitute(data, rule)
        zero(base.jacobi(base.bivector(U, V, pure)))
        if x == -3:
            wanted_U = s.Matrix([[1, a, 0], [0, 0, 0],
                                [2*alpha, a*alpha+gamma/3, -1]])
            wanted_V = s.Matrix([[a, b, 0], [1, a, 0],
                                [3*a*alpha+gamma/3, a*gamma+b*alpha+eta, -2*a]])
            wanted_Q = s.Matrix([[2*alpha, a*alpha+gamma/3, -1],
                                [a*alpha+gamma/3, 2*a*gamma/3+eta, -a],
                                [-1, -a, 0]])
            zero(U-wanted_U)
            zero(V-wanted_V)
            zero(Q-wanted_Q)
            zero([pure-c*c*(gamma*c+3*alpha-3*d)/3, Q.det()+eta])
            assert all(s.Poly(value, a, b).total_degree() <= 1 for value in Q)
            assert Q[0, 2] == -1 and Q[1, 2] == -a
        else:
            wanted_U = s.Matrix([[1, a/2, 0], [0, half, 0],
                                [5*alpha, a*alpha+gamma/2, -3*half]])
            wanted_V = s.Matrix([[2*a, b, 0], [0, a, 0],
                                [10*a*alpha, a*gamma+2*b*alpha, -3*a]])
            zero(U-wanted_U)
            zero(V-wanted_V)
            zero([pure-c*c*(gamma*c+8*alpha-4*d)/2])
            zero(Q)
    print('Contact row: exact two-branch decomposition; degree one or zero Q excludes exact e=2: PASS')


def normal_family(h):
    U = s.Matrix([[1, a, -a*a+2*a*h+b], [0, 0, 2*a-2*h], [0, 0, -1]])
    V = s.Matrix([[0, -a*h+b/2, -a*b+2*a*h*h+b*h],
                  [2, a+h, 4*b-2*h*h], [0, half, -a-h]])
    pure = d*(4*h*h*d*d+4*d-c*c)/2
    Q = s.Matrix([[0, 0, -2], [0, half, -a-h],
                  [-2, -a-h, 2*a*a-4*a*h-4*b+2*h*h]])
    return U, V, pure, Q


def rankthree_family(data):
    h = s.symbols('h')
    rule = dict.fromkeys(data[4], 0)
    rule.update({m[20]: -2*h, m[29]: half, m[39]: -1,
                 m[41]: -1, m[46]: h, m[47]: -2*h*h, m[55]: 1})
    zero([q.subs(rule, simultaneous=True) for q in expected_ideal('rank3')])
    U, V, pure, Q = substitute(data, rule)
    wanted_U, wanted_V, wanted_B, wanted_Q = normal_family(h)
    zero(U-wanted_U)
    zero(V-wanted_V)
    zero([pure-wanted_B])
    zero(Q-wanted_Q)
    pi = base.bivector(U, V, pure)
    zero(base.jacobi(pi))
    ell = common.ROWS['rank3']
    q = (Y.T*Q*Y)[0]
    pure_hom = y2*(4*h*h*y2*y2+4*y0*y2-y1*y1)/2
    zero([common.homogeneous_pfaffian(U, V, pure_hom)-(ell*Y)[0]*q,
          Q.det()+2, (ell*Q.adjugate()*ell.T)[0]])
    zero(ell*V-f*ell.diff(a)+s.diff(f, a)*ell)
    zero(ell*U+f*ell.diff(b)-s.diff(f, b)*ell)
    zero(V.T*Q+Q*V-f*Q.diff(a))
    zero(U.T*Q+Q*U+f*Q.diff(b))
    assert Q[0, 2] == -2 and s.Poly(Q[2, 2], a, b).coeff_monomial(a*a) == 2
    assert all(s.Poly(value, a, b).total_degree() <= 2 for value in Q)
    assert (V-2*a*U)[1, 0] == 2
    print('Rank-three row: one entire family; primitive degree two, det Q=-2, tangency and nonlogarithmicity: PASS')
    return h, U, V, pure, Q, pi


def rational_frame(h, U, V, pure, Q, pi):
    N = s.Matrix([[1, a, b],
                  [2*a, a*a+b, 2*a**3+(4*a-2*h)*f],
                  [a*a, a*b, a**4+(3*a*a-2*a*h)*f+2*f*f]])
    R = N/f
    J = s.Matrix([[0, 0, -1], [0, half, 0], [-1, 0, 0]])
    zero([N.det()-2*f**3])
    zero(R.diff(a)-R*V/f)
    zero(R.diff(b)+R*U/f)
    zero(Q-R.T*J*R)
    assert all(s.Poly(s.expand(value), a, b).total_degree() <= 3 for value in N)
    z = N*Y
    zero([z[0]-(common.ROWS['rank3']*Y)[0],
          z[1]*z[1]/2-2*z[0]*z[2]-f*f*(Y.T*Q*Y)[0]])
    assert J.det() == -half
    # The constant conic restricts to z1^2/2 on z0=0.
    Z = s.Matrix(s.symbols('z0:3'))
    zero([(Z.T*J*Z)[0].subs(Z[0], 0)-Z[1]**2/2])
    print('R=N/f is a rational horizontal frame; all parameters realize the trivial tangent-conic residual: PASS')


def smoothing_and_membership(h, U, V, pure, Q, pi):
    pi0 = pi.subs(h, 0)
    delta = s.zeros(4)
    entries = (a*b*b, 2*a*a-2*a*b*c, -a*b*d-a+b*c/2,
               2*a*b-2*b*b*c, -b*b*d+b, -c)
    for (i, j), value in zip(engine.PAIRS, entries):
        delta[i, j], delta[j, i] = value, -value
    t = s.symbols('t')
    deformation = pi0+t*delta
    zero(base.jacobi(deformation))
    zero([deformation[0, 1]-f-t*a*b*b])
    point = {a: 0, b: 0, c: 0, d: 1}
    pf = (deformation[0, 1]*deformation[2, 3]
          -deformation[0, 2]*deformation[1, 3]
          +deformation[0, 3]*deformation[1, 2])
    zero([pf.subs(point)+4, deformation[2, 3].subs(point)-2,
          deformation[0, 3].subs(point)+2])
    x0, x1, x2 = s.symbols('x0 x1 x2')
    cubic = x0*x0*x2-x0*x1*x1+t*x1*x2*x2
    gradient = [s.diff(cubic, x) for x in (x0, x1, x2)]
    zero([gradient[0].subs(x2, 0)+x1*x1,
          gradient[2].subs({x1: 0, x2: 0})-x0*x0,
          gradient[0].subs({x2: 1, x0: x1*x1/2}),
          gradient[1].subs({x2: 1, x0: x1*x1/2, t: x1**3}),
          gradient[2].subs({x2: 1, x0: x1*x1/2, t: x1**3})-9*x1**4/4])

    def dictionary(matrix):
        result = {}
        for ij in engine.PAIRS:
            terms = s.Poly(s.expand(matrix[ij]), *base.coords).terms()
            assert all(value.q == 1 for _, value in terms)
            result[ij] = {exponent: int(value) for exponent, value in terms if value}
        return {ij: value for ij, value in result.items() if value}

    integer_point = dictionary(2*pi0)
    integer_delta = dictionary(2*delta)
    # Exact membership in the 84-dimensional global space, including Delta.
    engine.coordinates(integer_point)
    engine.coordinates(integer_delta)
    assert not engine.jacobi(integer_point)
    assert not engine.jacobi(integer_delta)
    assert not engine.jacobi_derivative(integer_point, integer_delta)
    J = engine.derivative_matrix(integer_point)
    rank, rows, columns, minor = engine.rank_certificate(J)
    assert (rank, minor) == (65, 45)
    assert engine.det_mod([[J[i][j] for j in columns] for i in rows]) == 45
    assert DomainMatrix.from_Matrix(s.Matrix(J)).convert_to(s.QQ).rank() == 65
    print('Global compatible smoothing: smooth first pure for every t!=0, B and mixed part nonzero, rank four: PASS')
    print('At h=0: Jacobi rank 65 over QQ; a 65-minor is 45 mod 101. J-membership and irreducibility give the whole family: PASS')


def main():
    rank3 = poisson_ideal('rank3')
    contact = poisson_ideal('contact')
    contact_branches(contact)
    family = rankthree_family(rank3)
    rational_frame(*family)
    smoothing_and_membership(*family)
    print('PASS: the entire (u,e,d)=(0,2,1) input is the displayed family in J.')


if __name__ == '__main__':
    main()
