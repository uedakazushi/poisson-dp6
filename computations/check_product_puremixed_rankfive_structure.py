"""Exact finite algebra for the exhaustion of pure mixed rank five.

2026-12-10 / v0.60.  The universal five-plane wedge bound and the geometric
parabolic reduction are proved in the manuscript.  This file checks their
coordinate identities and the degree-separated parabolic classifications,
with all graph coefficients retained where a graph is present.
"""
from itertools import combinations

import sympy as s

import check_product_puremixed_rankthree as r
from check_product_puremixed_support_reduction import coefficient_matrix

a, b = s.symbols('a b')
x = s.Matrix([a, b])
E = r.elementary
UNIT = [s.Matrix([[1, 0], [0, 0]]), s.Matrix([[0, 1], [0, 0]]),
        s.Matrix([[0, 0], [1, 0]]), s.Matrix([[0, 0], [0, 1]])]


def wedge(u, v):
    return s.expand(s.det(s.Matrix.hstack(u, v)))


def wedges(fields):
    return [wedge(u, v) for u, v in combinations(fields, 2)]


def coefficients(forms):
    return coefficient_matrix(forms, (a, b))[0].T


def homogeneous(form, degree):
    return s.expand(sum(c*a**i*b**j for (i, j), c in
                        s.Poly(form, a, b).terms() if i+j == degree))


def conic_incidence_identities():
    z0, z1, z2 = s.symbols('z0 z1 z2')
    z = s.Matrix([z0, z1, z2])
    p = s.Matrix([1, 0, 0])
    t = s.symbols('t0:8')
    y = s.Matrix([[t[0], t[1], t[2]], [t[3], t[4], t[5]],
                  [t[6], t[7], -t[0]-t[4]]])
    f = s.expand(s.det(s.Matrix.hstack(p, z, y*z)))
    expected = t[6]*z0*z1-t[3]*z0*z2+t[7]*z1*z1 \
        -(t[0]+2*t[4])*z1*z2-t[5]*z2*z2
    assert s.expand(f-expected) == 0
    cm, _ = coefficient_matrix([s.diff(f, v) for v in t], (z0, z1, z2))
    assert cm.rank() == 5 and len(cm.T.nullspace()) == 3
    u = s.Matrix(1, 3, s.symbols('u0:3'))
    assert s.expand(s.det(s.Matrix.hstack(z, (p*u)*z, y*z))
                    +(u*z)[0]*f) == 0
    h = [s.diag(s.Rational(2, 3), -s.Rational(1, 3),
                -s.Rational(1, 3)), E(0, 1), E(0, 2)]
    for matrix in h:
        assert s.expand(s.det(s.Matrix.hstack(p, z, matrix*z))) == 0
    six = [E(i, j)-s.trace(E(i, j))*s.eye(3)/3
           for i in range(3) for j in range(2)]
    assert s.Matrix.hstack(*(m.reshape(9, 1) for m in six)).rank() == 6
    print('Incidence conic map: rank 5, kernel h_p; homogeneous exterior '
          'product identity and six-dimensional common-kernel contradiction: PASS')


def parabolic_block_types():
    c1, c2, c = s.symbols('c1 c2 c')
    diagonal = [UNIT[1], UNIT[2], s.diag(c2, -c1)]
    actual = wedges([m*x for m in diagonal])
    assert actual == [a*b, -c1*b*b, -c2*a*a]
    radial_conics = [wedge(x, m*x) for m in diagonal]
    assert all(s.expand(u-v) == 0 for u, v in zip(
        radial_conics, [-b*b, a*a, -(c1+c2)*a*b]))
    # tr(C) != 0 gives a full three-dimensional radial-conic image.
    cubic = [wedge(-x*l, m*x) for l in (a, b) for m in diagonal]
    cubic_matrix = coefficients(cubic)
    assert cubic_matrix[:, [0, 1, 3, 4]].det() != 0
    assert coefficients(actual).subs(c1, 0).rank() == 2
    assert coefficients(actual).subs(c2, 0).rank() == 2
    assert coefficients(actual).rank() == 3

    jordan = [UNIT[1], s.diag(1, -1), s.eye(2)-2*c*UNIT[2]]
    actual = wedges([m*x for m in jordan])
    assert actual == [-b*b, b*b-2*c*a*b, 2*a*b-2*c*a*a]
    determinant = s.factor(coefficients(actual).det())
    assert determinant in (4*c*c, -4*c*c)
    radial = coefficients([wedge(x, m*x) for m in jordan])
    assert s.factor(radial.det()) in (4*c, -4*c)
    cubic = coefficients([wedge(-x*l, m*x)
                          for l in (a, b) for m in jordan])
    assert cubic.rank() == 4
    print('Diagonal and Jordan two-by-two blocks: all exterior forms exact; '
          f'Jordan quadratic determinant={determinant}; point cubic rank 4: PASS')


def point_graph_degree_filtration():
    graph = s.symbols('g0:8')
    lifted = [m*x-x*(graph[2*i]*a+graph[2*i+1]*b)
              for i, m in enumerate(UNIT)]
    n = -a*x
    cross = [wedge(n, v) for v in lifted]
    assert cross == [-wedge(x, m*x)*a for m in UNIT]
    assert coefficients(cross).rank() == 3
    degree_two = [homogeneous(f, 2) for f in wedges(lifted)]
    assert degree_two == wedges([m*x for m in UNIT])
    assert coefficients(degree_two).rank() == 3
    print('Point-parabolic graph with all eight coefficients: independent '
          'cubic rank 3 and quadratic rank 3, hence k>=6: PASS')


def affine_graph_translation():
    f = s.symbols('f0:4')
    e1, e2 = s.Matrix([1, 0]), s.Matrix([0, 1])
    lifted = [m*x+v*e2 for m, v in zip(UNIT, f)]
    cross = [wedge(e1, v) for v in lifted]
    assert cross == [f[0], f[1], a+f[2], b+f[3]]
    cm = s.Matrix([[v.subs({a: 0, b: 0}) for v in cross],
                   [s.diff(v, a) for v in cross],
                   [s.diff(v, b) for v in cross]])
    assert cm[:, [0, 2, 3]].det() == f[0]
    assert cm[:, [1, 2, 3]].det() == f[1]
    quadratics = [homogeneous(v, 2) for v in wedges(lifted)]
    assert coefficients(quadratics).rank() == 3
    for m, v in zip(UNIT, lifted):
        translated = v.subs({a: a-f[2], b: b-f[3], f[0]: 0, f[1]: 0},
                            simultaneous=True)-m*x
        assert s.expand(translated[1]) == 0
        assert s.diff(translated[0], a) == s.diff(translated[0], b) == 0
    print('Affine graph with all four coefficients: k=5 forces f0=f1=0; '
          'actual translation removes the remaining graph: PASS')


def final_normal_forms():
    d1, d2 = E(1, 1)-s.eye(3)/3, E(2, 2)-s.eye(3)/3
    cases = {'A': [E(1, 2), E(2, 1), d2, E(1, 0), E(2, 0)],
             'B': [d1, E(1, 2), E(2, 1), d2, E(1, 0)]}
    for name, matrices in cases.items():
        brackets = s.Matrix.hstack(*(r.bracket(u, v).reshape(9, 1)
                                     for u, v in combinations(matrices, 2)))
        assert brackets.rank() == 5
        fields = [r.field(m, a, b) for m in matrices]
        assert coefficients(wedges(fields)).rank() == 5
        print(f'Final affine normal form {name}: q=k=5: PASS')
    d0 = E(0, 0)-s.eye(3)/3
    partner = [d0, d1, E(0, 2), E(1, 0), -E(1, 2)+E(2, 0)]
    commutator = r.bracket(partner[0], partner[-1])
    assert commutator == -E(2, 0)
    basis = s.Matrix.hstack(*(m.reshape(9, 1) for m in partner))
    assert basis.rank() == 5
    assert basis.row_join(commutator.reshape(9, 1)).rank() == 6
    assert coefficients(wedges([r.field(m, a, b) for m in partner])).rank() == 7
    print('Borel normal-family partner at (tau,q)=(0,1): non-Lie and k=7: PASS')



def main():
    conic_incidence_identities()
    parabolic_block_types()
    point_graph_degree_filtration()
    affine_graph_translation()
    final_normal_forms()
    print('Pure mixed rank-five structural finite algebra: PASS. '
          'The universal exhaustion is the manuscript proof; full target '
          'Jacobi exclusions are checked in five_exclusions.')


if __name__ == '__main__':
    main()
