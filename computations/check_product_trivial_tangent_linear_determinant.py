"""Exhaust the tangent-residual profiles u=e=1, deg(ell)=0,1,2.

2026-12-07 / v0.33. A constant congruence classifies every symmetric
linear Q with det(Q)=constant*(b-a*a). Full 64-coefficient metric
equations, the entire flatness ideal, all degree-at-most-two rows and
all ten pure coefficients leave one target orbit, in H_x. Its full
Jacobi tangent rank and a rational horizontal frame are also checked.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product as engine
import check_product_order_two_pencil_tangent as base

a, b, c, d = base.coords
f = b-a*a
third = s.Rational(1, 3)
half = s.Rational(1, 2)
Q = s.Matrix([[1, a, 0], [a, b, 0], [0, 0, -1]])
Y = s.Matrix([1, c, d])


def zero(values):
    assert all(s.cancel(value) == 0 for value in values)


def same_ideal(left, right, variables):
    assert list(base.gb(left, variables)) == list(base.gb(right, variables))


def symmetric_linear_normalization():
    """The exhaustive spectral reduction is proved in the section."""
    r, t, p, q = s.symbols('r t p q')
    D = s.Matrix([[r, t], [t, -r]])
    v = s.Matrix([p, q])
    block = s.Matrix([[1+a*r, a*t, a*p],
                      [a*t, 1-a*r, a*q], [a*p, a*q, b]])
    wanted = b*(1-a*a*(r*r+t*t))-a*a*(p*p+q*q)+a**3*(v.T*D*v)[0]
    zero([block.det()-wanted])
    O = s.Matrix([[p, -q], [q, p]])
    zero(O.T*O-(p*p+q*q)*s.eye(2))
    rotated = O.T*D*O
    zero([s.trace(rotated), rotated[0, 0]-(v.T*D*v)[0],
          rotated.det()-(p*p+q*q)**2*D.det()])
    # The nonsemisimple zero eigenspace of B gives this complete matrix.
    x, u, v0, q0, w = s.symbols('x u v q w')
    bad = s.Matrix([[a*x, 1+a*u, a*q0],
                    [1+a*u, b-1+a*v0, a*w],
                    [a*q0, a*w, b-2*a*u]])
    equations = base.coeffs([bad.det()+f])
    assert list(base.gb(equations, [x, u, v0, q0, w])) == [1]
    assert Q.det() == -f
    print('Constant-congruence reduction: both spectral types and exclusion of the Jordan type: PASS')


def all_metric_connections():
    equations = base.coeffs(list(base.V.T*Q+Q*base.V-f*Q.diff(a)+third*s.diff(f, a)*Q)
                            + list(base.U.T*Q+Q*base.U+f*Q.diff(b)-third*s.diff(f, b)*Q))
    solution = next(iter(s.linsolve(equations, base.xs)))
    free = sorted(set().union(*(value.free_symbols for value in solution)), key=str)
    indices = [23, 37, 38, 41, 43, 45, 53, 61, 62]
    assert free == [base.xs[i] for i in indices]
    rule = dict(zip(base.xs, solution))
    U = base.U.subs(rule, simultaneous=True).applyfunc(s.expand)
    V = base.V.subs(rule, simultaneous=True).applyfunc(s.expand)
    p1, p2, p3, p4, p5, p6, p7, p8, p9 = free
    displayed_U = s.Matrix([
        [-a*a*p9-a*p3+s.Rational(1, 6), -a*b*p9+a/2-b*p3, a*p7-p1],
        [a*p9+p3, a*a*p9+a*p3-third, a*p8+p2],
        [a*a*p8+a*p2+a*p7-p1, a*a*p7+a*b*p8-a*p1+b*p2, s.Rational(1, 6)]])
    displayed_V = s.Matrix([
        [-a*b*p9-a*p4+a/3, -b*b*p9-b*p4+b, b*p7+p6],
        [b*p9+p4, a*b*p9+a*p4-2*a/3, b*p8+p5],
        [a*b*p8+a*p5+b*p7+p6, a*b*p7+a*p6+b*b*p8+b*p5, a/3]])
    zero(U-displayed_U)
    zero(V-displayed_V)
    flat = base.coeffs(f*(U.diff(a)+V.diff(b))-s.diff(f, a)*U-s.diff(f, b)*V+V*U-U*V)
    expected = [p1+p5/2, p2, p3, p4-p5*p5, p5**3-p5, p6, p7, p8, p9]
    same_ideal(flat, expected, free)
    branches = []
    for z in (0, 1, -1):
        substitution = dict(zip(free, [-s.Rational(z, 2), 0, 0, z*z, z, 0, 0, 0, 0]))
        branches.append((U.subs(substitution), V.subs(substitution)))
    S = s.diag(1, 1, -1)
    zero(S.T*Q*S-Q)
    zero(S*branches[1][0]*S-branches[2][0])
    zero(S*branches[1][1]*S-branches[2][1])
    print('All 64 metric coefficients: dimension nine, exact flatness ideal, three exhaustive branches: PASS')
    return branches


def all_rows_and_pure_coefficients(branches):
    monomials = [1, a, b, a*a, a*b, b*b]
    p = s.symbols('ell0:18')
    ell = s.Matrix([[sum(p[6*i+j]*monomials[j] for j in range(6)) for i in range(3)]])

    def row_solution(U, V):
        equations = base.coeffs(list(ell*V-f*ell.diff(a)-4*a*ell/3)
                                + list(ell*U+f*ell.diff(b)-2*ell/3))
        return s.linsolve(equations, p)

    U0, V0 = branches[0]
    zero_row = [0]*18
    zero_row[8], zero_row[9] = -p[9], p[9]
    assert row_solution(U0, V0) == s.FiniteSet(tuple(zero_row))
    U, V = branches[1]
    wanted = (p[12], p[13], -p[14], 2*p[14], 0, 0,
              0, p[12], p[13], 0, p[14], 0,
              p[12], p[13], p[14], 0, 0, 0)
    assert row_solution(U, V) == s.FiniteSet(wanted)
    general_row = ell.subs(dict(zip(p, wanted)), simultaneous=True)
    zero([((general_row*Q.adjugate()*general_row.T)[0]
           - f*f*(4*p[12]*p[14]-p[13]**2))])
    # base.bivector is used with the same tangent f; no legacy checker runs.
    assert base.f == f
    jacobi = base.coeffs(base.jacobi(base.bivector(U, V)), base.coords)
    assert s.linsolve(jacobi, base.bs) == s.FiniteSet((0,)*10)
    pi = base.bivector(U, V, 0)
    zero(base.jacobi(pi))
    line = 1+a*c+d
    quad = (Y.T*Q*Y)[0]
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    zero([pf-line*quad/2])
    kappa = s.symbols('kappa')
    residual = base.coeffs([pf-kappa*(general_row*Y)[0]*quad], base.coords)
    same_ideal(residual, [kappa*p[12]-half, kappa*p[13], kappa*p[14]],
               [p[12], p[13], p[14], kappa])
    print('Every row of degree at most two and all ten pure coefficients: only d=1, B=0 survives: PASS')
    return U, V, pi


def rational_frame_and_membership(U, V, pi):
    N = s.Matrix([[1, a, 1], [a, b, a], [2*a*a-b, a*b, b]])
    zero([N.det()-2*f*f])
    zero(f*N.diff(a)-N*(V+2*s.diff(f, a)*s.eye(3)/3))
    zero(f*N.diff(b)-N*(-U+2*s.diff(f, b)*s.eye(3)/3))
    z = N*Y
    zero([z[1]**2-z[0]*z[2]-f*(Y.T*Q*Y)[0]])
    zero([z[0]-(1+a*c+d)])
    assert any(s.expand(value.subs(b, a*a)) != 0 for value in V-2*a*U)

    D = s.Matrix([[b, 0, -1], [-2*a, 2, 0], [b, -2*a, 1]])
    zero([D.det()-4*f])
    zero(D.adjugate()-2*N)
    zero(N.adjugate()-f*D)
    tf = lambda M: M-s.trace(M)*s.eye(3)/3
    # All six coefficients of one quarter of the exchanged determinant construction.
    zero(U-tf(D.diff(b)*D.adjugate())/4)
    zero(V+tf(D.diff(a)*D.adjugate())/4)
    determinant_pi = base.bivector(tf(D.diff(b)*D.adjugate()),
                                  -tf(D.diff(a)*D.adjugate()), 0)
    determinant_pi[0, 1], determinant_pi[1, 0] = D.det(), -D.det()
    zero(determinant_pi-4*pi)
    print('Rational horizontal frame, tangent residual and all-six-coefficient H_x determinant identification: PASS')


def tangent_certificate(pi):
    integer_pi = (2*pi).applyfunc(s.expand)
    point = {ij: {exponent: int(value) for exponent, value in s.Poly(integer_pi[ij], *base.coords).terms()
                  if value} for ij in engine.PAIRS if integer_pi[ij] != 0}
    engine.coordinates(point)
    assert not engine.jacobi(point)
    J = engine.derivative_matrix(point)
    rank = DomainMatrix.from_Matrix(s.Matrix(J)).convert_to(s.QQ).rank()
    certificate = engine.rank_certificate(J)
    assert rank == certificate[0] == 65 and certificate[3] == 21
    print('Full Jacobi rank 65 over QQ; nonzero 65-minor mod 101 = 21: PASS')


def main():
    symmetric_linear_normalization()
    branches = all_metric_connections()
    U, V, pi = all_rows_and_pure_coefficients(branches)
    rational_frame_and_membership(U, V, pi)
    tangent_certificate(pi)
    print('PASS: u=e=1 has one d=1 target orbit in H_x; d=0,2 are empty.')


if __name__ == '__main__':
    main()
