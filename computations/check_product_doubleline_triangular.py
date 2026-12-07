"""All reduced triangular regular-nilpotent double-line charts.

2026-12-07 / v0.38. Python 3 + SymPy. No scratch input is used.
The powers m47^2 and m34^2 are removed only for classification of closed
points. No assertion about the nonreduced chart is inferred from this.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_regular as regular

base = regular.base
engine = regular.engine
a, b, c, d = base.coords
m = base.xs
N = base.E(1, 0) + base.E(2, 1)
H = s.diag(-1, 0, 1)
K0 = s.diag(0, 1, -1)


def same_ideal(actual, expected, variables, domain=s.QQ):
    left = s.groebner(actual, *variables, domain=domain, order='grevlex')
    right = s.groebner(expected, *variables, domain=domain, order='grevlex')
    assert list(left) == list(right)
    return right


def scalar_equation(equations, expression):
    assert any(q != 0 and s.cancel(q / expression).is_Rational for q in equations)


def substitute(data, rule):
    U, V, B, free, equations = data
    result = regular.row_reduce(
        U.subs(rule, simultaneous=True), V.subs(rule, simultaneous=True),
        B.subs(rule, simultaneous=True),
        [s.expand(q.subs(rule, simultaneous=True)) for q in equations])
    return regular.polynomial_eliminate(*result)


def zero_weight(S, A, K, Z, B, C, D):
    delta = Z - K
    U = s.Matrix([[0, 0, 0], [1 + a*delta, 0, 0],
                  [a*A + b*K, 1 + a*Z + b*S, 0]])
    V = s.Matrix([[-1, 0, 0], [a*B - b*delta, 0, 0],
                  [a*C + b*(-2*A + B - D), a*D - b*Z, 1]])
    pure = -S*c**3/3 - Z*c*c - A*c + 2*delta*d + C/3
    return U, V, pure


def weighted(kind, k, h=0):
    diagonal = K0 if kind == 'minus' else H
    U, V = N + a*k*diagonal, H
    B = k*c*d if kind == 'minus' else k*c*(c*c - 2*d)
    z = h/k
    T = s.eye(3) + z*N + z*z*N*N/2
    return ((T*U*T.inv()).applyfunc(s.expand),
            (T*(V + z*U)*T.inv()).applyfunc(s.expand),
            s.expand(B.subs({c: c-z, d: d-z*c+z*z/2}, simultaneous=True)))


def closed_reduction():
    rule = dict.fromkeys(m[16:32], 0)
    rule.update({m[18]: 1, m[21]: 1, m[24]: 1, m[25]: 2})
    U, V, B = base.U.subs(rule), base.V.subs(rule), base.B
    equations = base.coeffs(base.jacobi(regular.pi_matrix(U, V, B)), base.coords)
    data = regular.row_reduce(U, V, B, equations)
    assert len(data[3]) == 32 and len(data[4]) == 95
    # The previously proved triangularity theorem is used on closed points.
    rule = {m[j]: 0 for j in [4, 6, 7, 47]}
    U, V, B, free, equations = regular.row_reduce(
        data[0].subs(rule), data[1].subs(rule), data[2].subs(rule),
        [s.expand(q.subs(rule)) for q in data[4]])
    assert len(free) == 18 and len(equations) == 38
    scalar_equation(equations, m[34]**2)
    data = substitute((U, V, B, free, equations), {m[34]: 0})
    assert len(data[3]) == 11 and len(data[4]) == 31
    scalar_equation(data[4], m[37]*(m[0]+m[1]))
    scalar_equation(data[4], 2*m[0]**2 + m[0]*m[1] - m[1]**2 + 3*m[1]*m[37])
    # These two equations give precisely the three alternatives in the text.
    k, h, invk = s.symbols('k h invk')
    for name, ratio in [('minus', -1), ('twice', 2)]:
        branch = substitute(data, {m[37]: 0, m[1]: ratio*m[0]})
        U, V, B, free, equations = branch
        rule = {m[0]: k, m[40]: h}
        values = ({m[35]: 0, m[41]: -h, m[5]: 2*h,
                   m[3]: -3*h*h/(2*k), m[42]: -h*h/k,
                   m[43]: -3*h**3/(2*k*k), m[45]: 2*h*h/k}
                  if name == 'minus' else
                  {m[35]: 0, m[41]: 2*h, m[5]: -h,
                   m[3]: 0, m[42]: -h*h/k, m[43]: 0, m[45]: -h*h/k})
        variables = [v for v in free if v not in rule] + [h, k, invk]
        # Work in QQ[k,h,...,invk]/(k*invk-1), not in QQ(k).
        # This certifies every nonzero k, including exceptional values.
        same_ideal([q.subs(rule, simultaneous=True) for q in equations]+[k*invk-1],
                   [s.together(v-value).as_numer_denom()[0]
                    for v, value in values.items()]+[k*invk-1], variables)
        rule.update(values)
        WU, WV, WB = weighted(name, k, h)
        base.zero(U.subs(rule, simultaneous=True)-WU)
        base.zero(V.subs(rule, simultaneous=True)-WV)
        base.zero([B.subs(rule, simultaneous=True)-WB])
    branch = substitute(data, {m[0]: 0, m[1]: 0})
    U, V, B, free, equations = branch
    X, Y, Z, K, S = m[40], m[41], m[5], m[35], m[37]
    for expression in [S*X, S*Y, Z*(X-Y)**2,
        20*K*X + 13*X*X - 32*X*Y - 20*X*Z + 12*Y*Y + 12*Y*Z,
        10*K*Y + X*X + 16*X*Y - 6*Y*Y - 6*Y*Z,
        3*S*m[42] - 3*(X-Y)**2 + 8*X*Z - 2*Y*Z]:
        scalar_equation(equations, expression)
    # The closed-point argument X=Y=0 is supplied in the text.
    rule = {X: 0, Y: 0}
    U, V, B = U.subs(rule), V.subs(rule), B.subs(rule)
    equations = [s.expand(q.subs(rule)) for q in equations]
    free = [v for v in free if v not in rule]
    S, A, K, Z, BB, C, D = [m[j] for j in [37, 3, 35, 5, 42, 43, 45]]
    delta = Z-K
    expected = [S*delta, S*BB, A*delta+K*BB, D*delta-Z*BB,
                BB*(4*A-BB+D)-4*C*delta]
    gb = same_ideal(equations, expected, free)
    WU, WV, WB = zero_weight(S, A, K, Z, BB, C, D)
    differences = base.coeffs(list(U-WU)+list(V-WV)+[B-WB], base.coords)
    assert all(gb.reduce(s.expand(q))[1] == 0 for q in differences)
    # Also compare directly with all original Jacobi coefficients.
    same_ideal(base.coeffs(base.jacobi(regular.pi_matrix(WU, WV, WB)), base.coords),
               expected, free)
    print('Full 64+10 -> closed 18/38 -> 11/31; two weighted branches and exact seven-variable/five-equation zero branch: PASS', flush=True)


def all_families():
    S, A, K, C, D, Z, h, BB, k = s.symbols('S A K C D Z h B k')
    families = [zero_weight(S, A, K, K, 0, C, D),
                zero_weight(0, -K*h, K, Z, (Z-K)*h, -3*K*h*h/4, Z*h),
                zero_weight(0, A, 0, 0, BB, C, BB-4*A)]
    for data in families + [weighted('minus', k), weighted('twice', k)]:
        pi = regular.pi_matrix(*data)
        base.zero(base.jacobi(pi))
        engine.coordinates(regular.dictionary(pi))
        pf = s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])
        assert s.expand(pf.subs({a: 0, b: 0})-(c*c-2*d)) == 0
    print('Five full normal families: universal globality, Jacobi, and rank four at every parameter: PASS', flush=True)
    return families


def new_components(show=False):
    S, A, K, C, D = s.symbols('S A K C D')
    pi = regular.pi_matrix(*zero_weight(S, A, K, K, 0, C, D))
    rule = {S: 3, A: 1, K: 2, C: 4, D: 5}
    point = regular.dictionary(pi.subs(rule))
    tangent = [regular.dictionary(pi.diff(v).subs(rule)) for v in [S, A, K, C, D]]
    tangent.append(point)
    J = s.Matrix(engine.derivative_matrix(point))
    DD = s.Matrix(engine.parameter_matrix(point, tangent))
    assert J*DD == s.zeros(J.rows, DD.cols)
    certificates = []
    for matrix, rank in [(J, 66), (DD, 18)]:
        assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank
        denominator = s.ilcm(*[q.q for q in matrix])
        integer = (matrix*denominator).applyfunc(int)
        certificate = engine.rank_certificate(integer.tolist())
        assert certificate[0] == rank
        certificates.append(certificate[3])
        if show:
            print('certificate:', certificate, flush=True)
    coordinates = engine.coordinates(point)
    assert s.Matrix(8, 8, coordinates[10:74]).rank() == 4
    discriminant = s.discriminant(pi[2, 3].subs(rule), c)
    assert discriminant == -s.Rational(160, 3)
    assert certificates == [78, 97]
    assert DomainMatrix.from_Matrix(s.Matrix(engine.parameter_matrix(point, []))).convert_to(s.QQ).rank() == 16
    print(f'New component and its distinct factor swap: QQ J66/D18, JD=0, mixed4, binary discriminant {discriminant}, mod101 minors {certificates}: PASS', flush=True)


def weighted_membership():
    eps, k = s.symbols('eps k')
    # First branch: a translated/rescaled triangle non-Lie family.
    U, V, B = N+a*k*K0, (1+eps*b)*H, k*c*d
    pi = base.bivector(U, V, B)
    pi[0, 1], pi[1, 0] = a*(1+eps*b), -a*(1+eps*b)
    base.zero(base.jacobi(pi))
    # For eps != 0 it is the known triangle family after the target 0<->2
    # permutation and a_old=eps*a, b_old=1+eps*b, scale eps, t=k/eps.
    old_a, old_b, old_c, old_d = base.coords
    import check_product_triangle_nonlie_components as triangle
    old = triangle.family().subs(triangle.parameter, k/eps)
    # The imported family is a SymPy skew matrix.
    coordinates = s.Matrix([eps*a, 1+eps*b, c/d, 1/d])
    jac = coordinates.jacobian(base.coords)
    transformed = (eps*jac.inv()*old.subs(dict(zip(base.coords, coordinates)), simultaneous=True)*jac.inv().T)
    base.zero((transformed-pi).applyfunc(s.cancel))
    # Second branch: conic/triangle family, with all k retained.
    U, V, B = N+a*k*H, (1+eps*b)*H, k*c*(c*c-2*d)
    pi = base.bivector(U, V, B)
    pi[0, 1], pi[1, 0] = a*(1+eps*b), -a*(1+eps*b)
    base.zero(base.jacobi(pi))
    # Direct formula for swap(rho_{-k,eps,-1}), followed by b'=b+1/eps.
    expected = s.zeros(4)
    values = [a*(1+eps*b), 1+a*k*c, c+2*a*k*d,
              (1+eps*b)*c, 2*(1+eps*b)*d, k*c*(c*c-2*d)]
    for ij, value in zip(engine.PAIRS, values):
        expected[ij], expected[ij[::-1]] = value, -value
    base.zero(pi-expected)
    print('Two nonzero-weight branches: universal shear, triangle Y_y^triangle and conic/triangle L_TC degeneration identities: PASS', flush=True)


def fourth_curve(k, t):
    """Polynomial quadratic deformation through every normalized fourth point."""
    def matrix(values):
        result = s.zeros(4)
        for ij, value in zip(engine.PAIRS, values):
            result[ij], result[ij[::-1]] = value, -value
        return result
    central = matrix([a, 1+(k-1)*a, c*(1+k*a)+b, c-(k-1)*b,
                      2*d-k*b*c, -k*c*c+2*(k-1)*d])
    delta = matrix([-2*k*b*((k-1)*a+1), 2*((k-1)*b-c), 2*d,
                    -2*(k*c*c-(k-1)*d), -2*k*c*d, 0])
    quadratic = matrix([0, 4*d*(k-1)*(a*k*(k-1)+k+1), 0,
                        -4*k*d*(k-1)*((k-1)*b-c),
                        4*k*d*d*(k-1), 4*k*d*d*(k-1)**2])
    return central+t*delta+t*t*quadratic


def fourth_membership(show=False):
    k, t, K, Z, h, z = s.symbols('k t K Z h z')
    pi = fourth_curve(k, t)
    base.zero(base.jacobi(pi))
    for i in range(4):
        for j in range(3):
            coefficient = pi.applyfunc(
                lambda value: s.expand(value).coeff(k, i).coeff(t, j))
            engine.coordinates(regular.dictionary(coefficient))
    # The full mixed tensor has the fixed four-dimensional left support
    # <a*d_a-b*d_b, b*d_a, d_a, d_b>, not just rank four at one point.
    rh = [pi[0, j].diff(a) for j in [2, 3]]
    rb = [pi[0, j].diff(b) for j in [2, 3]]
    ra = [pi[0, j].subs({a: 0, b: 0}) for j in [2, 3]]
    rd = [pi[1, j].subs({a: 0, b: 0}) for j in [2, 3]]
    base.zero([pi[0, j]-a*rh[j-2]-b*rb[j-2]-ra[j-2]
               for j in [2, 3]])
    base.zero([pi[1, j]+b*rh[j-2]-rd[j-2] for j in [2, 3]])
    original = regular.pi_matrix(*zero_weight(
        0, -K*h, K, Z, (Z-K)*h, -3*K*h*h/4, Z*h))
    forward = s.Matrix([a, b+z*a, c+z, d+z*c+z*z/2])
    jac = forward.jacobian(base.coords)
    inverse = {a: a, b: b-z*a, c: c-z, d: d-z*c+z*z/2}
    moved = (jac*original*jac.T).applyfunc(
        lambda value: s.expand(value.subs(inverse, simultaneous=True)))
    base.zero(moved-original.subs(h, h+2*z))
    diagonal = s.diag(K, K, 1, 1)
    moved = (diagonal*original.subs(h, 0)*diagonal/K).applyfunc(
        lambda value: s.cancel(value.subs({a: a/K, b: b/K}, simultaneous=True)))
    base.zero(moved-pi.subs({k: Z/K, t: 0}))
    rule = {k: 2, t: s.Rational(1, 2)}
    point = regular.dictionary(pi.subs(rule))
    J = s.Matrix(engine.derivative_matrix(point))
    tangents = [regular.dictionary(pi.diff(v).subs(rule)) for v in [k, t]]
    D = s.Matrix(engine.parameter_matrix(point, tangents+[point]))
    assert J*D == s.zeros(J.rows, D.cols)
    for label, matrix, rank, minor in [('J', J, 67, 100), ('D', D, 17, 52)]:
        assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank
        certificate = engine.rank_certificate(matrix.tolist())
        assert certificate[0] == rank and certificate[3] == minor
        if show:
            print('fourth family', label, certificate, flush=True)
    mixed = s.Matrix(8, 8, engine.coordinates(point)[10:74])
    assert mixed.rank() == 4
    assert engine.rank_certificate(mixed.tolist())[3] == 98
    base.zero([pi[0, 1].subs(rule)-(a-2*a*b-2*b),
               pi[2, 3].subs(rule)-(-2*c*c+2*d*d+2*d)])
    y0, y1, y2 = s.symbols('y0 y1 y2')
    source_q = y0*y1-2*y1*y2-2*y0*y2
    target_q = -2*y1*y1+2*y0*y2+2*y2*y2
    assert s.det(s.hessian(source_q, (y0, y1, y2))/2) == 1
    assert s.det(s.hessian(target_q, (y0, y1, y2))/2) == 2
    binary = s.expand(source_q.subs(y0, 0))
    assert binary.coeff(y1, 1).coeff(y2, 1)**2-4*binary.coeff(y1, 2)*binary.coeff(y2, 2) == 4
    assert s.discriminant(target_q.subs({y0: 0, y2: 1}), y1) == 16
    # Matrix model of the fixed source support: derived Heisenberg algebra
    # and distinct quotient weights (2,-1), unlike the source of B_y.
    hh, u, v, center = s.diag(0, 1, -1), base.E(1, 2), base.E(2, 0), base.E(1, 0)
    assert u*v-v*u == center
    assert hh*u-u*hh == 2*u and hh*v-v*hh == -v
    assert u*center-center*u == v*center-center*v == s.zeros(3)
    print('Fourth family: universal quadratic Poisson deformation, exact normalization, '
          'fixed mixed support4, conic/secant B_x point J67/D17 minors100/52: PASS',
          flush=True)


def fifth_curve(k, t):
    """A polynomial two-parameter family through every normalized fifth point."""
    ell = k*k-4*k+8
    def matrix(values):
        result = s.zeros(4)
        for ij, value in zip(engine.PAIRS, values):
            result[ij], result[ij[::-1]] = value, -value
        return result
    central = matrix([a, 1, c+a, c+k*a, 2*d+2*b+(k-4)*a*c, -c])
    delta = matrix([
        -k*(k-4)*a**3+2*(k-2)*a*b,
        -6*a*c-(k-2)*(c*c+d), -(k-2)*c*d,
        -(k-2)*((k-4)*a*c*c+k*a*d+2*c*d),
        -(k-2)*((k-4)*a*c*d+2*d*d), (k-4)*c**3])
    quadratic = matrix([
        4*a*b*b,
        -(4*(k-4)*a*a*c*c+4*k*a*a*d+4*a*b*c+ell*a*c*d
          +4*b*c*c+4*b*d),
        -d*(4*(k-4)*a*a*c+8*a*b+ell*a*d+4*b*c),
        -2*b*(2*(k-4)*a*c*c+2*k*a*d+2*b*c+ell*c*d),
        -2*b*d*(2*(k-4)*a*c+4*b+ell*d),
        k*(k-4)*c*d*d])
    cubic = -8*(k-2)*matrix([0, a*b*c*d, a*b*d*d,
                             b*b*c*d, b*b*d*d, 0])
    return central+t*delta+t*t*quadratic+t**3*cubic


def fifth_membership(show=False):
    k, t, A, BB, C, z = s.symbols('k t A B C z')
    pi = fifth_curve(k, t)
    base.zero(base.jacobi(pi))
    # Globality coefficient by coefficient over QQ[k,t].
    for i in range(4):
        for j in range(4):
            coefficient = pi.applyfunc(
                lambda value: s.expand(value).coeff(k, i).coeff(t, j))
            engine.coordinates(regular.dictionary(coefficient))
    central = regular.pi_matrix(*zero_weight(
        0, s.Integer(1), 0, 0, k, s.Integer(0), k-4))
    base.zero(pi.subs(t, 0)-central)
    base.zero([pi[0, 1]-a*(1-k*(k-4)*t*a*a+2*(k-2)*t*b+4*t*t*b*b),
               pi[2, 3]-c*(-1+(k-4)*t*c*c+k*(k-4)*t*t*d*d)])
    # Constant source and target transformations, with all parameters retained.
    original = regular.pi_matrix(*zero_weight(0, A, 0, 0, BB, C, BB-4*A))
    forward = s.Matrix([a, b+z*a, c+z, d+z*c+z*z/2])
    jac = forward.jacobian(base.coords)
    inverse = {a: a, b: b-z*a, c: c-z, d: d-z*c+z*z/2}
    moved = (jac*original*jac.T).applyfunc(
        lambda value: s.expand(value.subs(inverse, simultaneous=True)))
    expected = regular.pi_matrix(*zero_weight(
        0, A, 0, 0, BB, C+3*A*z, BB-4*A))
    base.zero(moved-expected)
    # z=-C/(3A), followed by (a,b)->(Aa,Ab) and total scale 1/A.
    diagonal = s.diag(A, A, 1, 1)
    moved = (diagonal*original.subs(C, 0)*diagonal/A).applyfunc(
        lambda value: s.cancel(value.subs({a: a/A, b: b/A}, simultaneous=True)))
    base.zero(moved-central.subs(k, BB/A))
    # Smooth conic/secant point, enough to identify the whole irreducible image.
    rule = {k: 1, t: 1}
    point = regular.dictionary(pi.subs(rule))
    J = s.Matrix(engine.derivative_matrix(point))
    tangents = [regular.dictionary(pi.diff(v).subs(rule)) for v in [k, t]]
    D = s.Matrix(engine.parameter_matrix(point, tangents+[point]))
    assert J*D == s.zeros(J.rows, D.cols)
    for label, matrix, rank, minor in [('J', J, 67, 16), ('D', D, 17, 69)]:
        assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank
        certificate = engine.rank_certificate(matrix.tolist())
        assert certificate[0] == rank and certificate[3] == minor
        if show:
            print('fifth family', label, certificate, flush=True)
    mixed = s.Matrix(8, 8, engine.coordinates(point)[10:74])
    assert mixed.det() == 98304 and int(mixed.det()) % 101 == 31
    y0, y1, y2 = s.symbols('y0 y1 y2')
    source_q = y0*y0+3*y1*y1-2*y0*y2+4*y2*y2
    target_q = -y0*y0-3*y1*y1-3*y2*y2
    assert s.det(s.hessian(source_q, (y0, y1, y2))/2) == 9
    assert s.det(s.hessian(target_q, (y0, y1, y2))/2) == -9
    assert s.discriminant(source_q.subs({y0: 1, y1: 0}), y2) == -12
    assert s.discriminant(target_q.subs({y0: 1, y1: 0}), y2) == -12
    print('Fifth family: universal cubic Poisson deformation, exact normalization, '
          'conic/secant C point J67/D17 minors16/69, mixed determinant98304: PASS',
          flush=True)


def main(show=False):
    closed_reduction()
    all_families()
    new_components(show)
    weighted_membership()
    fourth_membership(show)
    fifth_membership(show)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
