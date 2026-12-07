"""One nonlogarithmic triangle boundary: pencil rank two and regular rank one.

2026-12-07 / v0.37. Exact QQ identities, complete finite coefficient ideals,
and four new 16-dimensional components. The minimal rank-one pencil is not
claimed exhaustive here. No computational assertion uses a generic division.
"""
from argparse import ArgumentParser

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as engine
import check_product_puremixed_rankthree as shared
import check_product_order_two_pencil_tangent as base

a, b, c, d = shared.COORDS
x = s.symbols('x')
third = s.Rational(1, 3)
E = base.E
Hreg = s.diag(1, 0, -1)
Himage = s.diag(2*third, -third, -third)
Hkernel = s.diag(third, third, -2*third)


def field(matrix):
    z = matrix*s.Matrix([1, c, d])
    return s.Matrix([z[1]-c*z[0], z[2]-d*z[0]])


def wedge(matrix, other):
    return s.expand(s.det(s.Matrix.hstack(field(matrix), field(other))))


def lie(matrix, polynomial):
    v = field(matrix)
    return s.expand(v[0]*s.diff(polynomial, c)+v[1]*s.diff(polynomial, d)
                    -polynomial*(s.diff(v[0], c)+s.diff(v[1], d)))


def coefficients(expressions):
    return [v for q in expressions for v in s.Poly(s.expand(q), c, d).coeffs() if v]


def remaining(A, H, P, Q, B):
    return coefficients([lie(A, B), lie(H, B),
                         lie(P, B)-wedge(A, P),
                         lie(Q, B)-wedge(A-H, Q)])


def bivector(A, H, P, Q, B):
    result = base.bivector(a*A+P+b*Q, b*H, B)
    result[0, 1], result[1, 0] = a*b, -a*b
    return result


def pfaffian(pi):
    return s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])


def normal_forms():
    z = s.symbols('z0:8')
    H = sum((v*m for v, m in zip(z, base.target)), s.zeros(3))
    for name, P, Q, fixed, span in [
        ('regular', E(0, 1)+E(1, 2), s.zeros(3), Hreg,
         [E(0, 1)+E(1, 2), E(0, 2)]),
        ('image', E(0, 1), E(0, 2), Himage, [E(0, 1), E(0, 2)]),
        ('kernel', E(0, 2), E(1, 2), Hkernel, [E(0, 2), E(1, 2)]),
    ]:
        equations = list(H*P-P*H-P)+list(H*Q-Q*H-Q)
        solution = next(iter(s.linsolve(equations, z)))
        actual = H.subs(dict(zip(z, solution)))
        columns = s.Matrix.hstack(*(s.Matrix(9, 1, list(m)) for m in span))
        assert columns.row_join(s.Matrix(9, 1, list(actual-fixed))).rank() == len(span)
        assert len(set().union(*(q.free_symbols for q in actual))) == len(span)
    assert Hreg*(E(0, 1)+E(1, 2))-(E(0, 1)+E(1, 2))*Hreg == E(0, 1)+E(1, 2)
    print('All grading matrices; regular/image/kernel normalizations: PASS')


def full_coefficient_systems():
    y, p, q, r, t, k, ell = s.symbols('y p q r t k ell')
    A = s.diag(x, y, -x-y)
    P, Q = p*E(0, 1)+q*E(1, 2), r*E(0, 1)+t*E(1, 2)
    B = k*c*d+ell*c**3
    expected = [3*ell*y, p*(k+x+2*y)+3*ell*q, q*(k-2*x-y),
                r*(k+x+2*y-1)+3*ell*t, t*(k-2*x-y+2)]
    actual = remaining(A, Hreg, P, Q, B)
    variables = (ell, k, x, y, p, q, r, t)
    assert s.groebner(actual, *variables) == s.groebner(expected, *variables)
    assert s.expand(t*expected[2]-q*expected[4]) == -2*q*t
    # Complete rank-two regular branch q*r != 0, t=0.
    specialization = {t: 0, k: 2*third-y, x: third-y, ell: -p/(3*q)}
    # Simultaneous substitution, since every expression denotes the original variables.
    reduced = [s.factor(v.subs(specialization, simultaneous=True)) for v in expected]
    assert reduced == [-p*y/q, 0, 0, 0, 0]
    # Complete regular rank-one branch P=N,Q=0.
    one = {p: 1, q: 1, r: 0, t: 0, k: 2*x+y, ell: -x-y}
    assert [s.factor(v.subs(one, simultaneous=True)) for v in expected] == [-3*y*(x+y), 0, 0, 0, 0]
    # Cubic invariant spaces are solved with all ten coefficients.
    for H, basis in [(Hreg, [c*d, c**3]),
                     (Himage, [c*c, c*d, d*d]),
                     (Hkernel, [d, c*d, c*c*d])]:
        matrix = s.linear_eq_to_matrix(coefficients([lie(H, base.B)]), base.bs)[0]
        assert len(matrix.nullspace()) == len(basis)
        assert all(lie(H, monomial) == 0 for monomial in basis)
    z, w, h = s.symbols('z w h')
    Aimage = s.Matrix([[x, 0, 0], [0, y, z], [0, w, -x-y]])
    Bimage = w*c*c-(x+2*y)*c*d-z*d*d
    pi = bivector(Aimage, Himage, E(0, 1), E(0, 2), Bimage)
    assert not remaining(Aimage, Himage, E(0, 1), E(0, 2), Bimage)
    assert pfaffian(pi) == 0
    unknown = k*c*c+ell*c*d+h*d*d
    ideal = s.groebner(remaining(Aimage, Himage, E(0, 1), E(0, 2), unknown), k, ell, h, x, y, z, w)
    assert ideal == s.groebner([k-w, ell+x+2*y, h+z], k, ell, h, x, y, z, w)
    Akernel = s.Matrix([[x, z, 0], [w, y, 0], [0, 0, -x-y]])
    unknown = d*(k+ell*c+h*c*c)
    ideal = s.groebner(remaining(Akernel, Hkernel, E(0, 2), E(1, 2), unknown), k, ell, h, x, y, z, w, domain=s.QQ)
    assert ideal == s.groebner([k, h, z, w, x+y-third, ell+y+third], k, ell, h, x, y, z, w, domain=s.QQ)
    print('All regular and rank-one-pencil-space coefficient ideals; image branch Pf=0: PASS')


def families():
    A = s.diag(x, third-x, -third)
    return [
        ('nonlie', bivector(A, Hreg, E(1, 2), E(0, 1), (x+third)*c*d),
         b*d*((4*third-2*x)*a*c+2*d-b*c*c), 51),
        ('lie', bivector(A, Hkernel, E(0, 2), E(1, 2), (x-2*third)*c*d),
         -b*d*((x+third)*a*c+c*d-b*d), 31),
    ]


def exact_rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def certificate(name, matrix, rank, minor, show):
    cert = engine.rank_certificate(s.Matrix(matrix).tolist())
    assert cert[0] == rank and cert[3] == minor and exact_rank(matrix) == rank
    print(f'{name}: QQ rank {rank}, minor {minor} mod101 PASS')
    if show:
        print('  rows:', cert[1])
        print('  columns:', cert[2])


def component_certificates(show):
    for name, pi, pf, minor in families():
        assert all(v == 0 for v in base.jacobi(pi))
        assert s.expand(pfaffian(pi)-pf) == 0
        point = shared.engine_bivector(3*pi, {x: 2})
        direction = shared.engine_bivector(3*pi.diff(x), {})
        assert len(engine.coordinates(point)) == 84 and not engine.jacobi(point)
        assert s.Matrix(8, 8, engine.coordinates(point)[10:74]).rank() == 4
        jac = s.Matrix(engine.derivative_matrix(point))
        tangent = s.Matrix(engine.parameter_matrix(point, [direction, point]))
        assert jac*tangent == s.zeros(160, 18)
        certificate(name+' full Jacobi', jac, 68, minor, show)
        certificate(name+' actual family+G+scale', tangent, 16, 18, show)
        assert exact_rank(engine.parameter_matrix(point, [])) == 14
        assert exact_rank(engine.parameter_matrix(point, [point])) == 15
    cartan = [s.diag(1, -1, 0), s.diag(0, 1, -1)]
    vec = lambda m: s.Matrix(9, 1, list(m))
    for name, support, expected in [
        ('left', cartan+[E(1, 0), E(1, 2)], 4),
        ('nonlie right', cartan+[E(0, 1), E(1, 2)], 5),
        ('lie right', cartan+[E(0, 2), E(1, 2)], 4),
    ]:
        space = s.Matrix.hstack(*(vec(m) for m in support))
        brackets = [vec(m*n-n*m) for i, m in enumerate(support) for n in support[i+1:]]
        assert space.rank() == 4 and space.row_join(s.Matrix.hstack(*brackets)).rank() == expected
    for radical, image_dim, kernel_dim in [([E(1, 0), E(1, 2)], 1, 1),
                                          ([E(0, 2), E(1, 2)], 2, 2)]:
        assert s.Matrix.hstack(*radical).rank() == image_dim
        assert 3-s.Matrix.vstack(*radical).rank() == kernel_dim
    print('Four components: universal Jacobi/Pf, global84, mixed4, JD=0, G14/scale15/family16, support invariants PASS')


def main(show=False):
    normal_forms()
    full_coefficient_systems()
    component_certificates(show)
    print('One nonlogarithmic boundary, rank-two pencils and regular rank-one pencils: PASS')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
