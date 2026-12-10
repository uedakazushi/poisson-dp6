"""Triple-line pure part: all coefficients and exceptional-pencil certificate.

2026-12-10 / v0.64. Python 3 + SymPy; exact rational polynomial identities.
All 64 mixed and 10 second-pure coefficients remain independent in the Jacobi
check.  The exceptional nilpotent pencil is excluded by a polynomial identity
valid for every nonzero k, with no parameter specialization or omitted roots.
The stored certificate is an arithmetic circuit for 1 in the residual ideal;
verification does not run a Groebner-basis algorithm.  This is not a full
component-membership or scheme-structure calculation for the remaining types.
"""

import json
from pathlib import Path

import sympy as s
from sympy.polys.domains import QQ
from sympy.polys.rings import ring

import check_product as cp
import check_product_triangle_pure_reduction as triangle

base = triangle.base
a, b, c, d = base.coords
M, U, V = base.matrices, base.U, base.V
comm, field, zero = triangle.comm, triangle.field, triangle.zero


def curvature_coefficients():
    q = lambda i, j: comm(M[i], M[j])
    return {
        (0, 0): q(3, 2)+M[0]+M[1],
        (1, 0): q(3, 0)+q(5, 2)+3*M[6],
        (0, 1): q(1, 2)+q(3, 4)+3*M[7],
        (2, 0): q(3, 6)+q(5, 0),
        (0, 2): q(1, 4)+q(7, 2),
        (1, 1): q(1, 0)+q(3, 7)+q(5, 4)+q(6, 2),
        (3, 0): q(5, 6),
        (0, 3): q(7, 4),
        (2, 1): q(1, 6)+q(5, 7)+q(6, 0),
        (1, 2): q(1, 7)+q(6, 4)+q(7, 0),
    }


def exact_jacobi_system():
    curvature = U.diff(a)+V.diff(b)+comm(V, U)
    cc = curvature_coefficients()
    zero(curvature-sum((a**i*b**j*q for (i, j), q in cc.items()), s.zeros(3)))
    fields = [field(q) for q in M]
    cubics = []
    for k, entries in enumerate(triangle.BRACKETS):
        p, q = fields[k]
        polynomial = (p*s.diff(base.B, c)+q*s.diff(base.B, d)
                      -(s.diff(p, c)+s.diff(q, d))*base.B)
        polynomial += sum(coefficient*s.det(s.Matrix.hstack(fields[i], fields[j]))
                          for coefficient, i, j in entries)
        polynomial = s.expand(polynomial)
        assert s.Poly(polynomial, c, d).total_degree() <= 3
        cubics.append(polynomial)

    # The shared sparse Schouten engine is an independent implementation of
    # the matrix/field presentation above, with the same ordered global basis.
    coefficients = [1]+[0]*9+list(base.xs)+list(base.bs)
    pi = cp.sum_objects(zip(coefficients, cp.BASIS))
    jacobi_sparse = cp.jacobi(pi)

    def expression(polynomial):
        return s.Add(*(q*s.Mul(*(x**n for x, n in zip(base.coords, exponent)))
                       for exponent, q in polynomial.items()))

    jacobi = [expression(jacobi_sparse.get(ijk, {})) for ijk in cp.TRIPLES]
    zero(s.Matrix(jacobi[:2])-field(curvature))
    zero([jacobi[2]-sum(base.source[k][0]*cubics[k] for k in range(8)),
          jacobi[3]-sum(base.source[k][1]*cubics[k] for k in range(8))])
    print('All 64+10 coefficients: ten matrix and eight cubic Jacobi identities PASS', flush=True)


def trace_and_coordinate_identities():
    x, y = M[0], M[1]
    zero([s.trace(x**m*comm(x, y)) for m in (1, 2)])
    z = s.symbols('z')
    q = a*M[6]+b*M[7]
    highest = U.subs({a: z*a, b: z*b}, simultaneous=True).applyfunc(
        lambda p: s.Poly(p, z).coeff_monomial(z*z))
    zero(highest-a*q)
    zero(U.diff(a)+V.diff(b)-M[0]-M[1]-3*q)

    # A source translation adds (v*a-u*b)Q to S; it removes both linear
    # centralizer coefficients without changing C,D.
    u, v = s.symbols('u v')
    h = M[0]-M[1]
    ss = a*a*M[5]-a*b*h-b*b*M[4]
    shifted = (a*a*(M[5]+v*M[6])-a*b*(h+u*M[6]-v*M[7])
               -b*b*(M[4]+u*M[7]))
    zero(shifted-ss-(v*a-u*b)*q)

    # If x'=Lx, scaling the pushed-forward bivector by det(L)^(-1)
    # retains A=1 and sends the row (C,D) to det(L)^(-1)(C,D)L^(-1).
    # This action realizes an arbitrary pencil basis over C: take L=t*K^-1
    # with t^3=det(K).  The identity below has no choice of cube root.
    l00, l01, l10, l11 = s.symbols('l00 l01 l10 l11')
    ell = s.Matrix([[l00, l01], [l10, l11]])
    det = ell.det()
    transformed = ell.inv()/det
    zero([s.cancel(transformed.det()-det**(-3))])
    print('Trace nilpotence, translation and source-basis identities PASS', flush=True)


def tracezero_matrix(prefix):
    values = list(s.symbols(prefix+':8'))
    return s.Matrix([[values[0], values[2], values[3]],
                     [values[4], values[1], values[5]],
                     [values[6], values[7], -values[0]-values[1]]]), values


def exceptional_cubic_system():
    c0 = base.E(0, 1)+base.E(1, 2)
    d0 = base.E(1, 0)-base.E(2, 1)
    h, hs = tracezero_matrix('h')
    w, ws = tracezero_matrix('w')
    z, zs = tracezero_matrix('z')
    q = a*c0+b*d0
    ss = a*a*z-a*b*h-b*b*w
    equations = [p for entry in comm(q, ss) for p in s.Poly(entry, a, b).coeffs()]
    matrix, rhs = s.linear_eq_to_matrix(equations, hs+ws+zs)
    assert rhs == s.zeros(matrix.rows, 1)
    rows = list(range(18))+[19, 20, 21]
    columns = list(range(15))+[16, 17, 18, 20, 22, 23]
    assert matrix.extract(rows, columns).det() == -27
    alpha, beta, k = s.symbols('alpha beta k')
    normal = (alpha*a+beta*b)*q+k*q*q
    zero(comm(q, normal))
    # The three independent displayed kernel vectors plus the minor prove
    # exact rank 21, including all special values of their three parameters.
    normal_coeffs = [p for entry in normal for p in s.Poly(entry, a, b).coeffs()]
    assert s.Matrix(normal_coeffs).jacobian([alpha, beta, k]).rank() == 3

    # At k=0, the Jacobi identity puts X,Y in this common centralizer.
    zz, zzs = tracezero_matrix('j')
    centralizer, _ = s.linear_eq_to_matrix(list(comm(zz, c0))+list(comm(zz, d0)), zzs)
    assert centralizer.rank() == 8
    print('Exceptional cubic centralizer: rank 21 minor -27; common centralizer zero PASS', flush=True)
    return c0, d0


def exceptional_residual_system(c0, d0):
    k = s.symbols('k', nonzero=True)
    mm, ms = tracezero_matrix('m')
    xx, xs = tracezero_matrix('x')
    yy, ys = tracezero_matrix('y')
    variables = ms+xs+ys
    h = c0*d0+d0*c0
    m0, m1 = mm-k*h/2, mm+k*h/2
    m4, m5 = -k*d0*d0, k*c0*c0
    quadratic = [comm(m0, m5)+comm(c0, yy),
                 comm(m0, m1)+comm(m4, m5)+comm(xx, c0)+comm(d0, yy),
                 comm(m4, m1)+comm(xx, d0)]
    matrix, rhs = s.linear_eq_to_matrix([s.expand(z) for q in quadratic for z in q], variables)
    rows = [0, 1, 2, 3, 4, 5, 9, 10, 11, 12, 13, 14, 18, 19, 21]
    columns = [0, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 14, 15, 20, 22]
    assert s.factor(matrix.extract(rows, columns).det()) == 4*k**7

    # Explicit solution of every quadratic equation, over QQ[k,k^-1].
    m, x1, x5 = ms[1], xs[1], xs[5]
    y0, y1, y2, y3, y5, y7 = (ys[i] for i in (0, 1, 2, 3, 5, 7))
    normal_m = s.Matrix([
        [k/2-m/2+(y2-y5)/(2*k), (-3*x1+y3)/(2*k), -x5/k],
        [(y0+2*y1)/k, m, (3*x1+y3)/(2*k)],
        [y7/k, (-y0+y1)/k, -k/2-m/2-(y2-y5)/(2*k)]])
    normal_x = s.Matrix([
        [-(x1+y3)/2, -x5, 0],
        [-k*k-y2, x1, x5],
        [2*y0+y1, -k*k+y5, (-x1+y3)/2]])
    normal_y = s.Matrix([[y0, y2, y3], [y7, y1, y5], [0, y7, -y0-y1]])
    substitutions = {}
    for old, new in ((mm, normal_m), (xx, normal_x), (yy, normal_y)):
        for ij in ((0, 0), (1, 1), (0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)):
            substitutions[old[ij]] = new[ij]
    for equation in quadratic:
        zero(equation.subs(substitutions, simultaneous=True))
    free = [m, x1, x5, y0, y1, y2, y3, y5, y7]
    assert len(variables)-len(free) == len(rows)
    for q in free:
        assert substitutions[q] == q
    low = [comm(xx, yy)-2*mm,
           comm(m0, yy)+comm(xx, m5)-3*c0,
           comm(m4, yy)+comm(xx, m1)-3*d0]
    polynomials = [s.expand(4*k*z.subs(substitutions, simultaneous=True))
                   for q in low for z in q]
    assert all(s.denom(p) == 1 for p in polynomials)
    print('Exceptional quadratic system: complete 9-parameter solution, minor 4*k^7 PASS', flush=True)
    return k, free, polynomials


def verify_exceptional_certificate(k, free, polynomials):
    tau = s.symbols('t')
    variables = free+[k, tau]
    certificate_path = Path(__file__).with_name('product_tripleline_exceptional_certificate.json')
    certificate = json.loads(certificate_path.read_text())
    assert certificate['variables'] == [str(v) for v in variables]
    polynomial_ring, *_ = ring(variables, QQ, order='grevlex')
    inputs = [polynomial_ring.from_expr(q) for q in polynomials+[k*tau-1]]

    def decode(terms):
        return polynomial_ring.from_dict({tuple(exponent): QQ(coefficient)
                                          for exponent, coefficient in terms})

    values = []
    for index, node in enumerate(certificate['records']):
        if 'input' in node:
            value = inputs[node['input']]
        else:
            assert all(0 <= j < index for j, _ in node['terms'])
            value = sum((decode(multiplier)*values[j] for j, multiplier in node['terms']),
                        polynomial_ring.zero)
        values.append(value)
    assert values[certificate['last']] == polynomial_ring.one
    print(f'Exceptional residual ideal: exact identity 1 in I+(k*t-1), {len(values)} certificate nodes PASS', flush=True)


def main():
    exact_jacobi_system()
    trace_and_coordinate_identities()
    c0, d0 = exceptional_cubic_system()
    k, free, polynomials = exceptional_residual_system(c0, d0)
    verify_exceptional_certificate(k, free, polynomials)
    print('Triple-line pure reduction PASS: seven highest-pencil input types remain; no full membership claim.')


if __name__ == '__main__':
    main()
