"""All reduced triangular regular-nilpotent double-line charts.

2026-12-07 / v0.37. Python 3 + SymPy. No scratch input is used.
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


def main(show=False):
    closed_reduction()
    all_families()
    new_components(show)
    weighted_membership()


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
