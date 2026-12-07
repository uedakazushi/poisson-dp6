"""Exclude both-linear rows for a trivial tangent-source double-line residual.

2026-12-07 / v0.32. Exact QQ arithmetic. The previous three row patterns are
reused only as parameter-uniform coefficient identities. The extra primitive
row (a,b,0), with a base point on the conic, is retained and exhausted here.
"""
import sympy as s
import check_product_order_two_pencil_tangent as base
import check_product_order_two_both_linear as previous

a, b, c, d = base.coords
r = previous.r


def pole_identity_checks():
    k, x, z, y0, y1, y2 = s.symbols('k x z y0 y1 y2')
    alpha, beta = -(1+r)/3, (2*r-1)/3
    gamma = -alpha-beta
    A = s.Matrix([[beta, 0, 0], [0, alpha, 0], [x, z, gamma]])
    v = s.Matrix([0, 0, 1])
    m = s.Matrix([[0, 1, 0]])
    Q = k*v*m
    Y = s.Matrix([y0, y1, y2])
    base.zero(A*Q-Q*A-Q)
    assert s.expand(s.det(s.Matrix.hstack(Y, -A*Y, v))-r*y0*y1) == 0
    assert s.expand(-s.det(s.Matrix.hstack(Y, -A*Y, Q*Y))+k*r*y0*y1*y1) == 0
    # beta=gamma at r=1 is allowed: a Jordan entry x is kept.
    assert s.simplify((gamma-beta).subs(r, 1)) == 0
    assert s.simplify((gamma-alpha).subs(r, 1)) == 1
    base.zero((A*Q-Q*A-Q).subs(r, 1))
    print('Universal pole coefficient and sign; resonant r=1 with arbitrary Jordan entry: PASS')


def highest_degree_checks():
    v0, v1, v2, w0, w1, w2, q0, q1, q2 = s.symbols('v0 v1 v2 w0 w1 w2 q0 q1 q2')
    ell_c = s.Matrix([[a, a*a, 0]])
    m_c = s.Matrix([[q0+w0*a+v0*a*a, q1+w1*a+v1*a*a, q2+w2*a+v2*a*a]])
    pole = ell_c.T.cross(m_c.T)*m_c
    vb = s.Matrix([[v0, v1, v2]])
    lead = pole.applyfunc(lambda q: s.Poly(q, a).coeff_monomial(a**6))
    base.zero(lead-s.Matrix([0, 1, 0]).cross(vb.T)*vb)
    T = s.symbols('T')
    fifth = pole.subs({v0:0, v1:T, v2:0}).applyfunc(
        lambda q: s.Poly(q, a).coeff_monomial(a**5))
    base.zero(fifth-s.Matrix([w2, 0, T-w0])*s.Matrix([[0, T, 0]]))
    # Hence nonzero m_b is (0,T,0), and T!=0 forces w2=0,w0=T.
    print('Extra conic-base-point row: complete highest-degree reduction: PASS')


def extra_row_exclusion():
    ell = s.Matrix([[a, b, 0]])
    p0, p1, p2, p3, p4, p5 = s.symbols('p0:6')
    T, inverse = s.symbols('T inverse')
    cases = [
        ('nonzero b coefficient', s.Matrix([[p0+T*a, p2+p3*a+T*b, p4]]), T*r),
        ('zero b coefficient', s.Matrix([[p0+p1*a, p2+p3*a, p4+p5*a]]), r)]
    for name, m, denominator in cases:
        U, V, equations = previous.solve_pole_system(ell, m)
        free = sorted(set().union(*(q.free_symbols for q in equations)), key=str)
        G = base.gb(equations+[inverse*denominator-1], [inverse]+free)
        assert list(G) == [1]
        print('ell=(a,b,0), '+name+': complete localized coefficient ideal is [1]: PASS')


def inherited_three_rows():
    # These routines regenerate parameter identities and exact QQ ideal
    # equalities. They do not specialize r to half-integral sample values.
    previous.exclude_pencil_a()
    previous.exclude_pencil_b()
    previous.full_rank_rows()
    # The manuscript uses only r!=0, 4r+1!=0 for the zero-m_b full-rank case,
    # and the exact consequence 2r-1=0 for the remaining full-rank case.
    print('Previous three rows: parameter-uniform identities; integer r excludes r=-1/4 and r=1/2: PASS')


def main():
    pole_identity_checks()
    highest_degree_checks()
    inherited_three_rows()
    extra_row_exclusion()
    print('PASS: all four primitive linear simple-row types excluded for integer r != 0.')


if __name__ == '__main__':
    main()
