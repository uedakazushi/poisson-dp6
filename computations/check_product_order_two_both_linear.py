"""Exhaust both-linear rows in the tangent, order-two double-line problem.

2026-12-07 / v0.30. Python 3 + SymPy; all coefficients are exact.
The manuscript proves the local pole identity and the geometric normalizations.
This checker solves the full 64-variable global mixed system for each resulting
row pattern, retains all consistency equations, and verifies the complete
remaining branch and its explicit identification with the component C.
"""
import itertools
import sympy as s
import check_product_order_two_pencil_tangent as base
import check_product_conic_component as conic
import check_product as engine

a, b, c, d = base.coords
f = b-a*a
r = s.symbols('r')
T, u, v, w, z = s.symbols('T u v w z')
p0, p1, p2, p3, p4, p5 = s.symbols('p0 p1 p2 p3 p4 p5')


def zero(expressions):
    assert all(s.cancel(q) == 0 for q in expressions)


def coeffs(expressions):
    return base.coeffs(expressions)


def contains_constant_multiple(equations, wanted):
    """Only rational nonzero constant rescalings of an existing equation."""
    assert any(s.cancel(q/wanted).is_Rational and q != 0 for q in equations)


def solve_pole_system(ell, m):
    """Constant-matrix elimination; no division by any row or residue parameter."""
    beta = (2*r-1)/3
    ell_c, m_c = ell.subs(b, a*a), m.subs(b, a*a)
    q_c = ell_c.T.cross(m_c.T)*m_c
    equations = coeffs(list(ell*base.V-f*ell.diff(a)-beta*f.diff(a)*ell)
                      + list(ell*base.U+f*ell.diff(b)+beta*f.diff(b)*ell))
    equations += coeffs((base.V-2*a*base.U).subs(b, a*a)-q_c)
    variables = base.xs+(r,)
    matrix, rhs = s.linear_eq_to_matrix(equations, variables)
    # matrix has rational CONSTANT entries.  Independent rows are selected once;
    # every omitted equation is returned below as a consistency condition.
    assert all(q.is_Rational for q in matrix)
    _, indices = matrix.T.rref()
    solution = next(iter(s.linsolve((matrix[list(indices), :],
                                    rhs[list(indices), :]), variables)))
    sub = dict(zip(variables, solution))
    U = base.U.subs(sub, simultaneous=True).applyfunc(s.expand)
    V = base.V.subs(sub, simultaneous=True).applyfunc(s.expand)
    rr = solution[-1]
    alpha = -(1+rr)/3
    remaining = list(matrix*s.Matrix(solution)-rhs)
    remaining += coeffs(list(m*V-f*m.diff(a)-alpha*f.diff(a)*m)
                        + list(m*U+f*m.diff(b)+alpha*f.diff(b)*m))
    remaining = sorted(set(s.factor(q) for q in remaining)-{s.S.Zero}, key=str)
    return U, V, remaining


def exclude_pencil_a():
    ell = s.Matrix([[1, a, 0]])
    m = s.Matrix([[p0+p1*a, p2+p3*a+T*b, p4+p5*a]])
    _, _, eq = solve_pole_system(ell, m)
    x = base.xs
    wanted = [T*p5,
              p5*(2*T*p4+p0*p5-p1*p4),
              -p0*p4*p5+p1*p4*p4+2*p5*r,
              -2*T*p4*p4+p2*p5*p5-p3*p4*p5-p5,
              x[45]*p5+p1*p2*p4-2*p3*r,
              -T*p0*p4+x[11]*p4+p1*p2*p5-p1,
              x[13]*p4+p0+p2*p3*p5-p3,
              -T*p0*p4+T*p3*p4-2*T*r-T+x[13]*p5+x[53]*p4
              -p0*p3*p5+p1+p3*p3*p5,
              T*p0*p4+T*p2*p5-T*p3*p4-2*T*r+T-x[53]*p4+p1*p3*p4]
    for q in wanted:
        contains_constant_multiple(eq, q)
    # p5 != 0: the first two equations give T=0 and p0*p5=p1*p4;
    # the third is then 2*r*p5=0.  Thus p5=0 because r != 0.
    # p4 != 0: the third/fourth give p1=T=0, and the fifth gives p3=0.
    # p4=0: the sixth/fifth/seventh give p1=p3=p0=0; the last two
    # become -T*(2*r+1)=T*(1-2*r)=0, hence T=0 without an r restriction.
    zero([wanted[7].subs({p0:0,p1:0,p3:0,p4:0,p5:0})+T*(2*r+1),
          wanted[8].subs({p0:0,p1:0,p3:0,p4:0,p5:0})-T*(1-2*r)])
    print('ell=(1,a,0): all 64 coefficients; both closed branches force m constant: PASS')


def exclude_pencil_b():
    ell = s.Matrix([[1, b, 0]])
    # Nonzero b-coefficient of m: highest a-degree has already forced this form.
    m = s.Matrix([[p0, p1+u*a+T*b, p2]])
    _, _, eq = solve_pole_system(ell, m)
    e1 = T*p2*u-2*T*r-T+base.xs[53]*p2+p0
    e2 = T*p2*u-T+base.xs[53]*p2+p0
    contains_constant_multiple(eq, e1)
    contains_constant_multiple(eq, e2)
    assert s.expand(e1-e2) == -2*T*r  # Impossible for T*r != 0.
    # The zero b-coefficient branch retains ALL six remaining row coefficients.
    m = s.Matrix([[p0+p1*a, p2+p3*a, p4+p5*a]])
    _, _, eq = solve_pole_system(ell, m)
    for q in (2*r*p5, base.xs[53]*p5+p1, base.xs[45]*p5-2*r*p3):
        contains_constant_multiple(eq, q)
    print('ell=(1,b,0): both b-coefficient branches exhausted, m constant: PASS')


def full_rank_rows():
    ell = s.Matrix([[1, a, b]])
    # Do not infer the a-coefficient restriction when the b-coefficient vanishes.
    m0 = s.Matrix([[p0+p1*a, p2+p3*a, p4+p5*a]])
    _, _, eq0 = solve_pole_system(ell, m0)
    for q in (p1*(4*r+1), p0*(p0*p3-p1*p2),
              -p0*p0*p5+p0*p1*p4-2*p1*r+p1,
              -p0*p2*p5+p1*p2*p4-2*p3*r,
              -p0*p4*p5+p1*p4*p4+2*p5*r):
        contains_constant_multiple(eq0, q)
    # Half-integral r gives r*(4*r+1) != 0.  First p1=0, then split p0=0
    # and p0 != 0: in both branches p3=p5=0, so m is constant.
    m = s.Matrix([[T+u, T*a+v, T*b+w*a+z]])
    U, V, eq = solve_pole_system(ell, m)
    assert not ((U.free_symbols | V.free_symbols) & set(base.xs))
    inv = s.symbols('inv')
    variables = (inv, u, v, z, T, w, r)
    G = s.groebner(eq+[inv*T*r-1], *variables, domain=s.QQ)
    H = s.groebner([u, 2*v-w, w*w-2, 2*r-1, T*z-1, inv*T*r-1],
                  *variables, domain=s.QQ)
    assert list(G) == list(H)
    print('ell=(1,a,b): full consistency ideal on T*r != 0; r=1/2 only: PASS')
    return U, V


def polynomial_matrix(point):
    P = s.zeros(4)
    for (i, j), poly in point.items():
        P[i, j] = sum(q*s.prod(x**k for x,k in zip(base.coords, mon))
                      for mon,q in poly.items())
        P[j, i] = -P[i, j]
    return P


def push(P, forward, inverse, scalar=1):
    J = s.Matrix(forward).jacobian(base.coords)
    return (scalar*J*P*J.T).subs(inverse, simultaneous=True).applyfunc(s.cancel)


def full_branch_and_membership(U, V):
    normal = {T:s.sqrt(2)/2, u:0, v:s.sqrt(2)/2, w:s.sqrt(2),
              z:s.sqrt(2), r:s.Rational(1,2)}
    U0 = U.subs(normal, simultaneous=True).applyfunc(s.simplify)
    V0 = V.subs(normal, simultaneous=True).applyfunc(s.simplify)
    expected_U = s.Matrix([[-a,-a*(a+1),-2*a*a-a*b-4*a-b],
                           [1,a+1,4*a+b+4],[0,0,-1]])/2
    expected_V = s.Matrix([[2*a-b,-a*b+2*a+b,-2*a*b+4*a-b*b-2*b],
                           [-2,-2*a-2,2*b-4],[1,a+1,b+2]])/2
    zero(U0-expected_U); zero(V0-expected_V)
    B0 = -c*c*d/2+2*d**3+2*d*d
    equations = base.coeffs(base.jacobi(base.bivector(U0,V0)), base.coords)
    solution = s.linsolve(equations, base.bs)
    expected = tuple(s.Poly(B0,c,d).coeff_monomial(q) for q in base.monomials)
    assert solution == s.FiniteSet(expected)
    P0 = base.bivector(U0,V0,B0)
    zero(base.jacobi(P0))
    pf = P0[0,1]*P0[2,3]-P0[0,2]*P0[1,3]+P0[0,3]*P0[1,2]
    assert s.expand(pf+(1+a*c+b*d)*(1+(a+1)*c+(b+2*a+2)*d)**2/4) == 0
    point = {(i,j):dict(s.Poly(P0[i,j],*base.coords).terms())
             for i,j in itertools.combinations(range(4),2)}
    engine.coordinates(point)
    assert not engine.jacobi(point)
    # All nonzero T and both values of w are absorbed by weighted scaling.
    delta = s.symbols('delta', nonzero=True)
    sub = {T:s.sqrt(2)/(2*delta), u:0, v:s.sqrt(2)/2, w:s.sqrt(2),
           z:s.sqrt(2)*delta, r:s.Rational(1,2)}
    Ud = U.subs(sub, simultaneous=True).applyfunc(s.simplify)
    Vd = V.subs(sub, simultaneous=True).applyfunc(s.simplify)
    # Push only the first five coefficients here; the last is uniquely forced
    # by the full Jacobi system at the normalized representative.
    partial = base.bivector(Ud,Vd,0)
    transported = push(partial,[a/delta,b/delta**2,delta*c,delta**2*d],
                       {a:delta*a,b:delta**2*b,c:c/delta,d:d/delta**2},delta)
    zero(transported-base.bivector(U0,V0,0))
    # The sign w=-sqrt(2) gives the same expressions after delta=w/(2*T).
    opposite = dict(sub)
    for variable in (T,v,w,z): opposite[variable] = -opposite[variable]
    zero(U.subs(opposite,simultaneous=True)-Ud)
    zero(V.subs(opposite,simultaneous=True)-Vd)
    # Exact identification with the already certified component C.
    C = polynomial_matrix(conic.family(1,-1))
    forward = [a/(a+1),2*b/(a+1),-(c+1)/(c+d),1/(2*(c+d))]
    inverse = {a:a/(1-a), b:b/(2*(1-a)), c:-c/(2*d)-1,
               d:(c+1)/(2*d)+1}
    zero(push(C,forward,inverse,s.Rational(1,2))-P0)
    print('All nonzero parameters: scaling, full Jacobi solution, Pfaffian, and C identification: PASS')


def main():
    exclude_pencil_a()
    exclude_pencil_b()
    U,V = full_rank_rows()
    full_branch_and_membership(U,V)
    print('PASS: all both-linear row cases lie in C; no extra order-two input remains.')


if __name__ == '__main__':
    main()
