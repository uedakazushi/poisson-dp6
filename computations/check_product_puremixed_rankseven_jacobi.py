"""The remaining rank-seven Jacobi equations and monopole membership.

2026-12-10 / v0.62.  Exact polynomial identities reduce both Jacobi halves
to one cyclic three-by-three matrix condition.  The manuscript proves
irreducibility by a determinant-one torus bundle over a smooth cubic
threefold, then uses the certified smooth monopole point for membership.
No sampling or finite-field exhaustion is used for the global conclusion.
"""
from argparse import ArgumentParser

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product as cp
import check_product_puremixed_rankseven_cartan as cartan

w = s.symbols('w')
MODULUS = w*w+w+1
d = 2*w+1
Z = s.diag(1, w, -w-1)
L = s.diag(-w-1, 1, w)
U = [cartan.E(0, 1), cartan.E(1, 2), cartan.E(2, 0)]
V = [cartan.E(1, 0), cartan.E(2, 1), cartan.E(0, 2)]


def reduce(value):
    return s.rem(s.expand(value), MODULUS, w)


def zero(matrix):
    assert all(reduce(value) == 0 for value in matrix), matrix


def residual_numerators(matrix):
    """The eight cubic numerators before the invertibility equivalence.

    For an invertible matrix P, the first four correspond to
    H=P.T*L*P**(-T), the last four to H'=P*L*P**(-1).
    The manuscript proves that either four imply the other four.
    """
    result = []
    for conjugate in (matrix.T*L*matrix.adjugate().T,
                      matrix*L*matrix.adjugate()):
        result.extend(reduce(conjugate[i, (i+2) % 3]) for i in range(3))
        result.append(reduce(s.trace(conjugate*L**2)))
    return result


def collinear_bracket_identity():
    a = s.symbols('a')
    P = s.Matrix(3, 3, s.symbols('p0:9'))
    Q = s.Matrix(3, 3, s.symbols('q0:9'))
    x = s.Matrix(s.symbols('x0:3'))
    u = x*s.Matrix([[-x[1], x[0], 0]])
    v = x*s.Matrix([[-x[2], 0, x[0]]])

    def image(matrix):
        first = P*s.Matrix([matrix[0, 1], matrix[1, 2], matrix[2, 0]])
        second = Q*s.Matrix([matrix[1, 0], matrix[2, 1], matrix[0, 2]])
        return (a*s.trace(Z*matrix)*Z/3
                +sum((first[i]*V[i]+second[i]*U[i] for i in range(3)),
                     s.zeros(3)))

    ru, rv = image(u), image(v)
    scalar = s.trace(Z**2*(ru*rv-rv*ru))/3
    K = P.T*L**2*Q
    cubic = (sum(K[i, (i+2) % 3]*x[i]**3 for i in range(3))
             -s.trace(K)*x[0]*x[1]*x[2])
    assert reduce(scalar-d*x[0]*cubic/3) == 0

    # Clearing only det(P), which is a unit on the entire normal-form space.
    Qnumerator = a*a*L**2*P.adjugate().T*L**2
    Hnumerator = P.T*L*P.adjugate().T
    Hother = P*L*P.adjugate()
    zero(P.T*L**2*Qnumerator-a*a*Hnumerator*L**2)
    zero(P*L**2*Qnumerator.T-a*a*Hother*L**2)
    print('All collinear-plane parameters: central bracket cubic and '
          'both four-equation conjugate-matrix systems: PASS')


def cyclic_base_and_reverse_implication():
    t, n0, n1, n2 = s.symbols('t n0 n1 n2')
    N = s.Matrix([[0, n0, 0], [0, 0, n1], [n2, 0, 0]])
    H = t*L**2+N
    zero(L*H-w*w*H*L-t*(1-w*w)*s.eye(3))
    zero(H**3-(t**3+n0*n1*n2)*s.eye(3))
    assert reduce(s.trace(H)) == reduce(s.trace(H**2)) == 0
    assert reduce(H.det()-t**3-n0*n1*n2) == 0
    xi = s.symbols('xi')
    assert reduce(H.charpoly(xi).as_expr()
                  -(xi**3-t**3-n0*n1*n2)) == 0
    f = t**3+n0*n1*n2-1
    # A global identity excludes every point where all partials vanish.
    assert s.expand(t*s.diff(f, t)/3+n0*s.diff(f, n0)-f) == 1

    Y = s.Matrix(3, 3, s.symbols('y0:9'))
    equations = (Y*L-w*w*L*Y-t*(1-w*w)*s.eye(3)).applyfunc(reduce)
    coefficients = s.Matrix([s.diff(expr, entry) for expr in equations
                             for entry in Y]).reshape(9, 9)
    omega = (-1+s.sqrt(3)*s.I)/2
    field = s.QQ.algebraic_field(s.sqrt(3)*s.I)
    domain_matrix = DomainMatrix.from_Matrix(coefficients.subs(w, omega))
    assert domain_matrix.convert_to(field).rank() == 6
    zero(equations.subs(dict(zip(Y, t*L**2+N.T))))
    print('Cyclic cubic base: characteristic polynomial, global smoothness '
          'identity, and complete reverse q-commutation solution: PASS')


def smooth_monopole_point(show=False):
    family = cp.monopole_family()
    point = cp.sum_objects([(1, family[0]), (1, family[3])])
    assert not cp.jacobi(point)
    mixed = s.Matrix(8, 8, cp.coordinates(point)[10:74])
    assert cartan.rank(mixed) == 7
    jacobian = s.Matrix(cp.derivative_matrix(point))[:, 10:74]
    assert jacobian.shape == (160, 64) and cartan.rank(jacobian) == 45
    certificate = cp.rank_certificate(jacobian.tolist())
    assert certificate[0] == 45 and certificate[3] == 57
    if show:
        print('Pure Jacobi certificate (rank, rows, columns, minor mod101):',
              certificate)
    print('M_*+M_2: mixed rank7, pure 160-by-64 Jacobi rank45, '
          '45-by-45 minor 57 mod101: PASS')


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    arguments = parser.parse_args()
    collinear_bracket_identity()
    cyclic_base_and_reverse_implication()
    smooth_monopole_point(arguments.certificates)
    print('PASS: exact identities for the full rank-seven classification; '
          'torus-bundle irreducibility and global M membership are proved '
          'in the manuscript.')


if __name__ == '__main__':
    main()
