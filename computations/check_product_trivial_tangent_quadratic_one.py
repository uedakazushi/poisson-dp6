"""Exhaust tangent-source (u,e,d)=(1,2,1), including every special branch.

2026-12-07 / v0.34. Python 3 + SymPy. The common module starts with all
64 mixed and 10 second-pure coefficients. Exact ideal equalities leave
one rank-three-row family, identified in all six coefficients with H_x.
The other possible row has only a degree-one metric or a singular conic.
"""
import sympy as s
import check_product_order_two_pencil_tangent as base
import check_product_trivial_tangent_quadratic_metric as common

a, b, c, d = base.coords
f = base.f
Y = common.Y
y0, y1, y2 = Y
m = base.xs
zero = common.zero


def expected_ideal(name):
    if name == 'rank3':
        zeros = [20, 29, 33, 34, 38, 39, 43, 46, 47, 57, 58, 60, 62]
        return ([m[j] for j in zeros] + [m[41]+1, m[55]+1,
                m[36]-m[63], m[45]-m[63], m[54]-m[63]])
    x, alpha, beta, gamma, eta = m[41], m[5], m[43], m[45], m[29]
    zeros = [3, 11, 18, 20, 46, 47, 49, 51, 53, 54, 55, 61]
    return ([m[j] for j in zeros] + [m[13]-2*(x+1)*alpha-beta,
            m[17]-(x-3)/4, m[19]+x*alpha, m[21]+(x+1)*gamma/4,
            m[27]-(x+3)*gamma/2, (x+1)*(x+3), eta*(x+3),
            eta*(beta-6*alpha), (x+1)*(beta-6*alpha)])


def poisson_ideal(name):
    U, V, pure, Q, free = common.linear_factor_system(1, name)
    indices = ([20, 29, 33, 34, 36, 38, 39, 41, 43, 45, 46, 47, 54, 55, 57, 58, 60, 62, 63]
               if name == 'rank3' else
               [11, 13, 17, 18, 19, 20, 21, 27, 29, 3, 41, 43, 45, 46, 47, 49, 5, 51, 53, 54, 55, 61])
    assert free == [m[j] for j in indices]
    pure_affine = pure.subs({y0: 1, y1: c, y2: d}, simultaneous=True)
    equations = base.coeffs(base.jacobi(base.bivector(U, V, pure_affine)), base.coords)
    wanted = expected_ideal(name)
    assert common.short_gb(equations, free) == list(base.gb(wanted, free))
    print(name+': exact full Jacobi ideal, all parameters and pure coefficients retained: PASS')
    return U, V, pure_affine, Q, free, wanted


def specialize(data, imposed=None):
    U, V, pure, Q, free, ideal = data
    imposed = {} if imposed is None else imposed
    equations = [s.expand(q.subs(imposed, simultaneous=True)) for q in ideal]
    solution = next(iter(s.linsolve(equations, free)))
    rule = dict(zip(free, solution))
    rule.update(imposed)
    return (U.subs(rule, simultaneous=True).applyfunc(s.expand),
            V.subs(rule, simultaneous=True).applyfunc(s.expand),
            s.expand(pure.subs(rule, simultaneous=True)),
            Q.subs(rule, simultaneous=True).applyfunc(s.expand))


def contact_branches(data):
    x, alpha, beta, gamma, eta = m[41], m[5], m[43], m[45], m[29]
    # x=-1 forces eta=0; x=-3 forces beta=6*alpha. Both roots are retained.
    U, V, pure, Q = specialize(data, {x: -1, eta: 0})
    wanted_U = s.Matrix([[s.Rational(2, 3), a, 0], [0, -s.Rational(1, 3), 0],
                         [alpha, a*alpha, -s.Rational(1, 3)]])
    wanted_V = s.Matrix([[a/3, b, 0], [1, a/3, 0],
                         [a*beta+gamma, a*gamma+b*beta, -2*a/3]])
    wanted_Q = s.Matrix([[alpha, (a*beta+gamma)/2, -s.Rational(1, 2)],
                         [(a*beta+gamma)/2, a*gamma+b*beta-b*alpha, -a/2],
                         [-s.Rational(1, 2), -a/2, 0]])
    zero(U-wanted_U)
    zero(V-wanted_V)
    zero(Q-wanted_Q)
    zero([pure, Q.det()-(alpha-beta)*f/4])
    assert all(s.Poly(q, a, b).total_degree() <= 1 for q in Q)
    zero(base.jacobi(base.bivector(U, V, pure)))

    U, V, pure, Q = specialize(data, {x: -3, beta: 6*alpha})
    wanted_U = s.Matrix([[s.Rational(2, 3), a/2, 0], [0, s.Rational(1, 6), 0],
                         [3*alpha, a*alpha+gamma/2, -s.Rational(5, 6)]])
    wanted_V = s.Matrix([[4*a/3, b, 0], [0, a/3, 0],
                         [6*a*alpha, a*gamma+2*b*alpha+eta, -5*a/3]])
    zero(U-wanted_U)
    zero(V-wanted_V)
    zero([pure-c*c*(gamma*c-2*d+4*alpha)/2])
    zero(Q-s.diag(0, eta/2, 0))
    zero(base.jacobi(base.bivector(U, V, pure)))
    print('Contact row: two exhaustive branches; metric degree <=1 or det Q=0, so exact e=2 is empty: PASS')


def rankthree_family(data):
    U, V, pure, Q = specialize(data)
    k = m[63]
    wanted_U = s.Matrix([[-a*k+s.Rational(2, 3), -a*a*k+a, a*a-a*b*k],
                         [k, a*k-s.Rational(1, 3), b*k], [0, 0, -s.Rational(1, 3)]])
    wanted_V = s.Matrix([[a/3-b*k, -a*b*k+b, a*b-b*b*k],
                         [1, a/3, b], [k, a*k, -2*a/3+b*k]])
    zero(U-wanted_U)
    zero(V-wanted_V)
    zero([pure])
    ell = common.ROWS['rank3']
    h = (ell*Y)[0]
    q = f*y2*y2+h*(k*y1+(2*a*k-1)*y2-k*k*h)
    zero([(Y.T*Q*Y)[0]-q, Q.det()+k*k*f/4, (ell*Q.adjugate()*ell.T)[0]])
    zero([common.homogeneous_pfaffian(U, V, 0)-h*q])
    zero(base.jacobi(base.bivector(U, V, 0)))
    # Nonzero constant entry and a nonzero degree-two coefficient certify
    # primitive homogeneous degree two at every k != 0, without specialization.
    assert Q[0, 0] == -k*k
    assert s.Poly(Q[2, 2], a, b).coeff_monomial(b*b) == -k*k
    assert all(s.Poly(value, a, b).total_degree() <= 2 for value in Q)
    zero(ell*V-f*ell.diff(a)+2*f.diff(a)*ell/3)
    zero(ell*U+f*ell.diff(b)-2*f.diff(b)*ell/3)
    zero(V.T*Q+Q*V-f*Q.diff(a)+f.diff(a)*Q/3)
    zero(U.T*Q+Q*U+f*Q.diff(b)-f.diff(b)*Q/3)
    assert (V-2*a*U)[1, 0].subs({a: 0, b: 0}) == 1
    print('Rank-three row: all k != 0 have primitive degree-two Q, det Q=-k^2*f/4, tangency and nonlogarithmicity: PASS')
    return U, V, Q, q, k


def determinant_membership(U, V, Q, q, k):
    D = s.Matrix([[-a, -b, b], [1, 0, b*k-a], [0, 1, -a*k]])
    R = D.adjugate()
    tf = lambda M: M-s.trace(M)*s.eye(3)/3
    zero([D.det()-f, R.det()-f*f])
    zero(U-tf(D.diff(b)*R))
    zero(V+tf(D.diff(a)*R))
    determinant_pi = base.bivector(tf(D.diff(b)*R), -tf(D.diff(a)*R), 0)
    determinant_pi[0, 1], determinant_pi[1, 0] = D.det(), -D.det()
    zero(determinant_pi-base.bivector(U, V, 0))
    assert all(s.Poly(value, a, b).total_degree() <= 1 for value in D)
    zero(f*R.diff(a)-R*(V+2*f.diff(a)*s.eye(3)/3))
    zero(f*R.diff(b)-R*(-U+2*f.diff(b)*s.eye(3)/3))
    z = R*Y
    h = (common.ROWS['rank3']*Y)[0]
    zero([z[0]-(a-b*k)*h-f*y1, z[1]-a*k*h-f*y2, z[2]-h])
    zero([f*q-(z[1]**2-z[1]*z[2]+k*z[0]*z[2])])
    constant_conic = s.Matrix([[0, 0, k/2], [0, 1, -s.Rational(1, 2)],
                               [k/2, -s.Rational(1, 2), 0]])
    assert constant_conic.det() == -k*k/4
    # Its restriction to z2=0 is z1^2: a smooth conic with its tangent line.
    zero([z[2]*(z[1]**2-z[1]*z[2]+k*z[0]*z[2])-f*h*q])
    print('Linear determinant D_k, rational horizontal frame, tangent residual, exact all-six-coefficient H_x identification: PASS')


def main():
    # The universal two-type obstruction is checked in the common checker.
    rank3 = poisson_ideal('rank3')
    contact = poisson_ideal('contact')
    contact_branches(contact)
    determinant_membership(*rankthree_family(rank3))
    print('PASS: all (u,e,d)=(1,2,1) structures lie in the displayed H_x family; all other row types are excluded.')


if __name__ == '__main__':
    main()
