"""Minimal-residue zero boundary: two new generically double components.

2026-12-08 / v0.45. Python 3 + SymPy, exact QQ and rational function fields.
The factor exchanges give four components.  All nu=0,T=0 points are
assigned.  The finite normal forms with T!=0 are retained without claiming
their full membership here.  No scratch inputs or cached certificates are used.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_log_general as general

base, regular, engine = general.base, general.regular, general.engine
a, b, c, d = base.coords
six = general.six
f, u, v, k = s.symbols('f u v k')
r0, r1, w0, w1 = s.symbols('r0 r1 w0 w1')
R, W = r0+r1*c, w0+w1*c


def family(Q, L, F, T=0, rr=R, ww=W):
    return six([a, 0, a, Q+a*T, rr+L*(d-b)+a*ww, F-Q])


def full_families():
    return {
        'tr': (family(u*c+v*c*c, 2*u+v*c, f*c**3),
               (f, u, v, r0, r1, w0, w1)),
        'dl': (family(k*c*(c-1), k*(c-1), f*c*c*(c-1)),
               (f, k, r0, r1, w0, w1))}


def certification_families():
    return {
        'tr': (family(u*c+v*c*c, 2*u+v*c, 2*c**3, rr=0, ww=c),
               (u, v), (2, 1), (3, 1)),
        'dl': (family(k*c*(c-1), k*(c-1), f*c*c*(c-1), rr=1, ww=c),
               (f, k), (2, 3), (2, 3))}


def universal_direction(pi, parameters, pivot_values):
    """A fully specified rational section of the full Jacobi kernel.

    Fix delta_A=0, delta_B=d.  Select the lexicographic independent mixed
    columns at pivot_values, then the independent rows of their transpose.
    Solve that square system over QQ(parameters), put the other mixed
    coefficients to zero, and verify every one of the 160 equations.
    Column indices are the zero-based standard 84-basis indices.
    """
    J = s.Matrix(engine.derivative_matrix(regular.dictionary(pi)))
    A, rhs = J[:, 10:74], -J[:, 75]
    rule = dict(zip(parameters, pivot_values))
    columns = A.subs(rule).rref()[1]
    selected = A[:, list(columns)]
    rows = selected.subs(rule).T.rref()[1]
    square = selected[list(rows), :]
    assert square.rows == square.cols == 58
    augmented = square.row_join(rhs[list(rows), :])
    reduced, pivots = DomainMatrix.from_Matrix(augmented).to_field().rref()
    assert pivots == tuple(range(58))
    solution = reduced.to_Matrix()[:, -1]
    delta = s.zeros(84, 1)
    for index, value in zip(columns, solution):
        delta[10+index] = s.factor(value)
    delta[75] = 1
    base.zero(J*delta)
    return delta, tuple(columns), tuple(rows)


def integral_vector(vector):
    denominator = s.ilcm(*[value.q for value in vector])
    vector = vector*denominator
    return vector/s.igcd(*list(vector))


def certify(show=False):
    expected = {'tr': (72, 51, 4, 47), 'dl': (68, 38, 52, 19)}
    sparse_points = {
        'tr': {10: -308, 11: -642, 12: 34, 16: -221, 18: -778,
               19: -1454, 20: -136, 24: -134, 38: 68, 41: 710,
               50: 34, 51: -34, 56: 134, 63: -117, 69: 676,
               71: 169, 75: 68},
        'dl': {10: 122, 11: 62, 12: -6, 13: -14, 16: -98,
               18: 90, 19: 126, 20: -18, 21: 56, 23: -56,
               24: -72, 34: 24, 35: -36, 36: -6, 41: -54,
               50: 99, 51: 41, 56: -81, 61: 35, 63: -42,
               69: -42, 71: 42, 75: 18}}
    for name, (pi, parameters) in full_families().items():
        base.zero(base.jacobi(pi))
        general.globality(pi, parameters)
        pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
        expected_pf = f*a*c**3 if name == 'tr' else f*a*c*c*(c-1)
        assert s.expand(pf-expected_pf) == 0
    for name, (pi, parameters, values, pivot_values) in certification_families().items():
        delta, columns, rows = universal_direction(pi, parameters, pivot_values)
        rule = dict(zip(parameters, values))
        point = regular.dictionary(pi.subs(rule))
        derivatives = [regular.dictionary(pi.diff(x).subs(rule)) for x in parameters]
        J = s.Matrix(engine.derivative_matrix(point))
        D = s.Matrix(engine.parameter_matrix(point, derivatives+[point]))
        epsilon = integral_vector(delta.subs(rule))
        assert {i: value for i, value in enumerate(epsilon) if value} == sparse_points[name]
        eps_object = engine.sum_objects(zip(epsilon, engine.BASIS))
        obstruction = s.Matrix(engine.coordinates(engine.jacobi(eps_object),
                                                  engine.TARGET, engine.TKEYS))
        assert J*D == s.zeros(160, D.cols)
        assert J*epsilon == s.zeros(160, 1)
        matrices = [J, D, D.row_join(epsilon), J.row_join(obstruction)]
        for label, matrix, rank, minor in zip(
                ('J', 'D', '[D|delta]', '[J|Jac(delta)]'), matrices,
                (66, 17, 18, 67), expected[name]):
            assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank
            assert all(value.is_Integer for value in matrix)
            certificate = engine.rank_certificate(matrix.tolist())
            assert certificate[0] == rank and certificate[3] == minor
            if show:
                print(name, label, certificate, flush=True)
        assert s.Matrix(8, 8, engine.coordinates(point)[10:74]).rank() == 3
        if show:
            print(name, 'universal pivot columns', columns)
            print(name, 'universal pivot rows', rows)
            print(name, 'integer transverse direction', sparse_points[name])
        print(name+': universal Jacobi/globality/kernel direction; QQ ranks 66/17/18/67: PASS', flush=True)


def normal_forms():
    q0, q1, q2, ell, t0, t1 = s.symbols('q0 q1 q2 ell t0 t1')
    Q, L, T = q0+q1*c+q2*c*c, ell+q2*c, t0+t1*c
    # f is nonzero in these five normal forms; divide the entire first
    # identity by f before any row operation. No resonance parameter is inverted.
    cases = [
        (f*c**3, u*c+v*c*c, 2*u+v*c, 2, 'c3'),
        (f*c*c*(c-1), k*c*(c-1), k*(c-1), 1, 'c2(c-1)'),
        (f*c*c, k*c, k, 1, 'c2'),
        (f*c, k*c, 0, 1, 'c'),
        (f, u+v*c, -v, 2, '1')]
    for F, normal_Q, normal_L, dimension, name in cases:
        equation = s.cancel((Q*s.diff(F, c)-(s.diff(Q, c)+L)*F)/f)
        A, rhs = s.linear_eq_to_matrix(s.Poly(equation, c).all_coeffs(), (q0, q1, q2, ell))
        assert rhs == s.zeros(rhs.rows, 1) and 4-A.rank() == dimension
        assert s.expand(normal_Q*s.diff(F, c)-(s.diff(normal_Q, c)+normal_L)*F) == 0
        B = s.expand(F-normal_Q)
        obstruction = s.expand(T*s.diff(B, c)-t1*B-(1+normal_L)*T)
        coeff = s.Poly(obstruction, c)
        if name in ('c3', 'c2(c-1)', 'c2'):
            degree = s.degree(F, c)
            assert coeff.coeff_monomial(c**degree) == (degree-1)*f*t1
            assert s.Poly(obstruction.subs(t1, 0), c).coeff_monomial(c**(degree-1)) == degree*f*t0
        elif name == 'c':
            assert s.expand(obstruction-(-c*t1+t0*(f-k-1))) == 0
        else:
            assert s.expand(obstruction-((v-1)*c*t1+(u-f)*t1-t0)) == 0
    # F=0, T!=0. The coefficients are stated without division by t0 or t1.
    B = -Q
    obstruction = s.expand(T*s.diff(B, c)-t1*B-(1+L)*T)
    expected = [
        -2*q2*t1, -3*q2*t0-(ell+1)*t1,
        q0*t1-(q1+ell+1)*t0]
    base.zero([x-y for x, y in zip(s.Poly(obstruction, c).all_coeffs(), expected)])
    print('Five nonzero multiple-root forms and all T resonances; F=0 coefficients: PASS', flush=True)


def lower_degree_limits():
    eps = s.symbols('eps')
    bridges = [
        (f*c*c*(1+eps*c), k*c*(1+eps*c), k*(1+eps*c), f*c*c, k*c, k),
        (f*c*(1+eps*c)**2, k*c*(1+eps*c), eps*k*c, f*c, k*c, 0),
        (f*(1+eps*c)**3, u+v*c+(eps*v-eps*eps*u)*c*c,
         -v+3*eps*u+(eps*v-eps*eps*u)*c, f, u+v*c, -v)]
    for F, Q, L, F0, Q0, L0 in bridges:
        assert s.expand(Q*s.diff(F, c)-(s.diff(Q, c)+L)*F) == 0
        pi = family(Q, L, F)
        base.zero(base.jacobi(pi))
        base.zero(pi.subs(eps, 0)-family(Q0, L0, F0))
        parameters = tuple(sorted(pi.free_symbols-set(base.coords), key=str))
        general.globality(pi, parameters)
    print('Three polynomial degenerations retaining arbitrary R,W and all zero coefficients: PASS', flush=True)


def main(show=False):
    normal_forms()
    certify(show)
    lower_degree_limits()
    print('Four components and general double local rings use the geometric arguments in the text.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true', help='print exact minor index sets and transverse vectors')
    main(parser.parse_args().certificates)
