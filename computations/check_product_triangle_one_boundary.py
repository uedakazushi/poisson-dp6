"""One nonlogarithmic triangle boundary and minimal nilpotent components.

2026-12-07 / v0.38. Exact QQ identities, complete finite coefficient ideals,
four mixed-rank-four and two mixed-rank-three 16-dimensional components.
No computational assertion uses a generic division.
"""
from argparse import ArgumentParser

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as engine
import check_product_puremixed_rankthree as shared
import check_product_order_two_pencil_tangent as base
import check_product_puremixed_ss as ss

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


def minimal_family():
    H = s.diag(third, -2*third, third)
    return bivector(s.diag(x, 0, -x), H, E(0, 1)+E(2, 1),
                    s.zeros(3), -x*c*d)


def push(pi, forward, inverse):
    jac = s.Matrix(forward).jacobian((a, b, c, d))
    transformed = jac*pi*jac.T
    substitution = dict(zip((a, b, c, d), inverse))
    return transformed.applyfunc(
        lambda value: s.cancel(value.subs(substitution, simultaneous=True)))


def minimal_semisimple_system():
    H = s.diag(third, -2*third, third)
    y, z, h, w, k, ell = s.symbols('y z h w k ell')
    A = s.Matrix([[x, 0, z], [0, y, 0], [w, 0, -x-y]])
    B = c*(k+ell*d+h*d*d)
    assert A*H == H*A
    unknowns = s.symbols('central0:8')
    general = sum((coefficient*matrix for coefficient, matrix
                   in zip(unknowns, base.target)), s.zeros(3))
    centralizer = s.linear_eq_to_matrix(list(general*H-H*general), unknowns)[0]
    assert len(centralizer.nullspace()) == 4
    full = s.linear_eq_to_matrix(coefficients([lie(H, base.B)]), base.bs)[0]
    assert len(full.nullspace()) == 3
    assert all(lie(H, monomial) == 0 for monomial in (c, c*d, c*d*d))
    expected = [2*k-w, ell+x+2*y, h*(2*x+y)+z*(x+2*y),
                w*(2*h+z), w*y]
    variables = (k, ell, h, x, y, z, w)
    assert s.groebner(remaining(A, H, E(0, 1), s.zeros(3), B),
                     *variables, domain=s.QQ) == s.groebner(
                         expected, *variables, domain=s.QQ)
    # The w != 0 branch extends to this polynomial three-parameter family.
    M = A.subs({y: 0, z: -2*h})
    pi = bivector(M, H, E(0, 1), s.zeros(3),
                  c*(w/2-x*d+h*d*d))
    assert all(q == 0 for q in base.jacobi(pi))
    assert s.expand(pfaffian(pi)-b*c*(-2*a*d*d*h+2*a*d*x-a*w+2*c*d)/2) == 0
    assert (M*M).extract((0, 2), (0, 2)) == (x*x-2*h*w)*s.eye(2)
    # In the w=0 irreducible branch, this constant projective shear
    # diagonalizes A on the explicitly stated open set 2*x+y != 0.
    shear = z/(2*x+y)
    T = s.eye(3)+shear*E(0, 2)
    assert (T*A.subs(w, 0)*T.inv()).applyfunc(s.cancel) == s.diag(x, y, -x-y)
    assert T*H*T.inv() == H and T*E(0, 1)*T.inv() == E(0, 1)
    transformed_B = c*(-(x+2*y)*d+(h+shear*(x+2*y))*d*d)
    assert s.cancel((2*x+y)*(transformed_B+(x+2*y)*c*d)-c*d*d*expected[2]) == 0
    # Exact all-parameter identification of the diagonal branch with F3.
    grade = s.symbols('grade')
    Hdiag = s.diag(grade+1, grade, -2*grade-1)
    diagonal_pi = bivector(s.diag(x, y, -x-y), Hdiag, E(0, 1),
                          s.zeros(3), -(x+2*y)*c*d)
    moved = push(diagonal_pi, (a/b, 1/b, 1/d, c/d),
                 (a/b, 1/b, d/c, 1/c))
    expected_pi = ss.family().subs({
        ss.lam: 2*x+y-1, ss.kappa: -3*grade-1, ss.mu: 1,
        ss.u: -1, ss.v: -x-2*y, ss.w: 0}, simultaneous=True)
    assert all(s.expand(value) == 0 for value in moved-expected_pi)
    print('Minimal semisimple resonance: full coefficient ideal, two branches, F3 identification PASS')


def lie_generated_dimension(support):
    vec = lambda matrix: s.Matrix(9, 1, list(matrix))
    basis = list(support)
    while True:
        matrix = s.Matrix.hstack(*(vec(m) for m in basis))
        old_rank = matrix.rank()
        for i, left in enumerate(list(basis)):
            for right in list(basis)[i+1:]:
                bracket = left*right-right*left
                candidate = matrix.row_join(vec(bracket))
                if candidate.rank() > matrix.rank():
                    matrix = candidate
                    basis.append(bracket)
        if matrix.rank() == old_rank:
            return old_rank


def minimal_component_certificates(show):
    pi = minimal_family()
    assert all(q == 0 for q in base.jacobi(pi))
    assert s.expand(pfaffian(pi)-b*c*(a*d*x+c*d-c)) == 0
    point = shared.engine_bivector(3*pi, {x: 2})
    direction = shared.engine_bivector(3*pi.diff(x), {})
    assert len(engine.coordinates(point)) == 84 and not engine.jacobi(point)
    assert s.Matrix(8, 8, engine.coordinates(point)[10:74]).rank() == 3
    jac = s.Matrix(engine.derivative_matrix(point))
    tangent = s.Matrix(engine.parameter_matrix(point, [direction, point]))
    assert jac*tangent == s.zeros(160, 18)
    certificate('minimal nonlie full Jacobi', jac, 68, 23, show)
    certificate('minimal nonlie actual family+G+scale', tangent, 16, 56, show)
    assert exact_rank(engine.parameter_matrix(point, [])) == 14
    assert exact_rank(engine.parameter_matrix(point, [point])) == 15
    H = s.diag(third, -2*third, third)
    A = s.diag(1, 0, -1)
    assert lie_generated_dimension([H, A, E(0, 1)+E(2, 1)]) == 4
    assert lie_generated_dimension([H, A, E(0, 1)+E(1, 2)]) == 5
    assert lie_generated_dimension(
        [s.diag(-third, 2*third, -third),
         s.diag(-third, -third, 2*third), E(1, 0)]) == 3
    print('Two minimal nonlie components: universal Jacobi/Pf, QQ68/16, mixed3, Lie closures 3/4 versus old 5 PASS')


def main(show=False):
    normal_forms()
    full_coefficient_systems()
    component_certificates(show)
    minimal_semisimple_system()
    minimal_component_certificates(show)
    print('One nonlogarithmic boundary, rank-two pencils and regular rank-one pencils: PASS')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
