"""Triangle cross-coefficient membership and two smooth mixed-rank-five components.

2026-12-09 / v0.54. Exact projective identifications with the existing
triangle/zero-pure families, an actual conic pencil for the exceptional
common-image axes, and full 84-coordinate tangent certificates.
"""
from argparse import ArgumentParser

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product_triangle_one_boundary as ob
import check_product_triangle_two_boundaries as two
import check_product_triangle_minimal as minimal
import check_product_triangle_commuting_cross as cross
import check_product_triangle_zero_pure_components as zp

a, b, c, d = ob.a, ob.b, ob.c, ob.d
E, zero, third = ob.E, two.zero, s.Rational(1, 3)


def six(values):
    result = s.zeros(4)
    for (i, j), value in zip(ob.engine.PAIRS, values):
        result[i, j], result[j, i] = value, -value
    return result


def matrix_from_field(vector):
    z = s.symbols('z0:8')
    matrix = sum((x*M for x, M in zip(z, ob.base.target)), s.zeros(3))
    equations = ob.coefficients(list(ob.field(matrix)-s.Matrix(vector)))
    solution = next(iter(s.linsolve(equations, z)))
    return matrix.subs(dict(zip(z, solution)))


def homogeneous_matrices(pi):
    result = [
        matrix_from_field([s.diff(pi[0, 2], a), s.diff(pi[0, 3], a)]),
        matrix_from_field([s.diff(pi[1, 2], b), s.diff(pi[1, 3], b)]),
        matrix_from_field([s.diff(pi[0, 2], b), s.diff(pi[0, 3], b)]),
        matrix_from_field([s.diff(pi[1, 2], a), s.diff(pi[1, 3], a)])]
    zero(pi-cross.bivector(*result))
    return result


def homogeneous_identifications():
    """Recover all six coefficients, retaining the full free parameter."""
    forward = [(b-1)/a, (b+1)/a, c, d]
    inverse = [2/(b-a), (a+b)/(b-a), c, d]
    u, v = zp.u, zp.v
    for kind in ('rho', 'chi'):
        pi = (zp.rho_family().subs(zp.t, -1) if kind == 'rho'
              else zp.chi_family().subs(zp.t, 1/(v-1)))
        source = -two.push(pi, forward, inverse)/2
        matrices = homogeneous_matrices(source)
        if kind == 'rho':
            # This constant target projectivity is followed by a -> i*a.
            T = s.Matrix([[1, 0, 3], [-s.I, 0, s.I], [0, 2, 0]])
            x = -u/3
            C = s.diag(x, x, -2*x)
            wanted = [C/2-ob.Himage, C/2+ob.Himage, E(0, 1), E(0, 1)]
        else:
            # v!=0,1; the omitted x-values are recovered by closure.
            T = s.Matrix([[(v-1)**2, 0, -3*(v-1)],
                          [v-1, -2*v, 1], [-(v-1), -2*v, -1]])
            x = 2/(3*(v-1))
            wanted = [s.diag(x, -1-2*x, 1+x),
                      s.diag(-x, -x-1, 1+2*x), E(0, 1), E(0, 2)]
        assert s.factor(T.det()) != 0
        normalized = [(T*M*T.inv()).applyfunc(s.cancel) for M in matrices]
        if kind == 'rho':
            normalized[2] *= s.I
            normalized[3] *= -s.I
        for actual, expected in zip(normalized, wanted):
            zero(actual-expected)
        # Equivariance of projective fields transports these four matrix
        # identities to all four mixed coefficients; both pure coefficients
        # were already checked by homogeneous_matrices.
        zero(cross.bivector(*normalized)-cross.bivector(*wanted))
        print(kind, 'full projective identification: PASS', flush=True)

    # The non-semisimple C term is not discarded at x=0.
    x, w = s.symbols('x w')
    C = s.diag(x, x, -2*x)+w*E(2, 1)
    T = s.eye(3)-w*E(2, 1)/(3*x)
    zero(T*C*T.inv()-s.diag(x, x, -2*x))
    zero(T*ob.Himage*T.inv()-ob.Himage)
    zero(T*E(0, 1)*T.inv()-E(0, 1))
    pi = cross.proportional_family(x, w)
    zero(ob.base.jacobi(pi))
    minimal.global84(pi)
    print('Proportional (x,w) family: dense x!=0 identification and polynomial extension PASS', flush=True)


def image_exceptional(t):
    return cross.image_family(-third, -t*E(0, 2), t*E(1, 2))


def proportional_exceptional(t):
    return cross.proportional_family(2*third, 0, -t*E(1, 2), -t*E(0, 2))


def image_pencil():
    t, epsilon = s.symbols('t epsilon')
    pi = image_exceptional(t)
    pencil = pi+epsilon*six([-t, 0, -c, c*c, c*d, 0])
    zero(ob.base.jacobi(pencil))
    minimal.global84(pencil)
    assert s.expand(pencil[0, 1]-(a*b-epsilon*t)) == 0
    assert pencil[2, 3] == 0
    # The conic x1*x2-epsilon*t*x0^2 is nonsingular for epsilon*t!=0,
    # and its intersection with x0=0 consists of two distinct points.
    x0, x1, x2 = s.symbols('x0 x1 x2')
    conic = x1*x2-epsilon*t*x0*x0
    hessian = s.hessian(conic, (x0, x1, x2))
    assert s.factor(hessian.det()) == 2*epsilon*t
    assert conic.subs(x0, 0) == x1*x2
    other = cross.image_family(-third, -t*E(2, 1), -t*E(0, 1))
    zero(-two.push(pi, [b, a, -d, -c], [b, a, -d, -c])-other)
    print('Common-image exceptional axes: universal conic pencil and exchange PASS', flush=True)


def certify_component(show):
    t = s.symbols('t')
    pi_t = proportional_exceptional(t)
    zero(ob.base.jacobi(pi_t))
    minimal.global84(pi_t)
    pi = pi_t.subs(t, 1)
    zero(pi-six([a*b, a*c-b*c*c-d, -b*c*d,
                 -c*(a*c+b-d), -d*(a*c+2*b-d), 0]))
    pf = d*(a*a*c*c+2*a*b*c-2*a*c*d-b*b*c*c-2*b*d+d*d)
    zero([ob.pfaffian(pi)-pf])
    zero(two.push(pi, [t*a, t*b, c, d], [a/t, b/t, c, d])-pi_t)
    other = cross.proportional_family(-2*third, 0, -t*E(0, 2), t*E(1, 2))
    zero(-two.push(pi_t, [b, a, -c, -d], [b, a, -c, -d])-other)
    exchanged = pi.subs({a: c, b: d, c: a, d: b}, simultaneous=True).extract(
        (2, 3, 0, 1), (2, 3, 0, 1))
    for name, current, expected_minors in (
            ('Z triangle 5 x', pi, (37, 8, 8)),
            ('Z triangle 5 y', exchanged, (25, 16, 85))):
        point = ob.shared.engine_bivector(current, {})
        assert not ob.engine.jacobi(point)
        assert s.Matrix(8, 8, ob.engine.coordinates(point)[10:74]).rank() == 5
        J = s.Matrix(ob.engine.derivative_matrix(point))
        G = s.Matrix(ob.engine.parameter_matrix(point, []))
        D = s.Matrix(ob.engine.parameter_matrix(point, [point]))
        assert J*D == s.zeros(J.rows, D.cols)
        for label, matrix, expected_rank, expected_minor in zip(
                ('J', 'G', 'D'), (J, G, D), (68, 15, 16), expected_minors):
            assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == expected_rank
            certificate = ob.engine.rank_certificate(matrix.tolist())
            assert certificate[0] == expected_rank and certificate[3] == expected_minor
            if show:
                print(name, label, certificate, flush=True)
        print(name, 'QQ ranks J/G/D=68/15/16; mixed5; JD=0; minors',
              expected_minors, 'PASS', flush=True)
    print('Proportional exceptional axes: one nonzero orbit, exchange, and closure PASS', flush=True)


def main(show=False):
    homogeneous_identifications()
    image_pencil()
    certify_component(show)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
