"""A concrete recognized K_vee concurrent-common-kernel input, not a component claim.

2026-12-10 / v0.66. Python 3 + SymPy. No scratch inputs are needed.
The first pure curve consists of three concurrent lines; the second pure
curve is a triple line for t!=0. The differential of the displayed group/scale/parameter family has rank16
at t=1,2, whereas the full Zariski tangent space is 17 dimensional.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_order_two_pencil_tangent as base
import check_product_doubleline_regular as regular
import check_product_doubleline_kernel_completion as known

a, b, c, d = base.coords
t = s.symbols('t')
engine = regular.engine


def family():
    values = [a*a-a, -a*c+b+d, -a*a*c-a*a+a*b+a*d+a,
              -a*c*c-a*c+b*c+b+c*d+d+t,
              -a*b*c-a*b-a*c*d-a*d+a*t+b*b+2*b*d+b+d*d+d, t]
    pi = s.zeros(4)
    for ij, value in zip(engine.PAIRS, values):
        pi[ij], pi[ij[::-1]] = value, -value
    return pi


def exact_rank(matrix, expected):
    assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == expected


def zero_sparse(tensor):
    assert all(s.expand(value) == 0
               for polynomial in tensor.values() for value in polynomial.values())


def compatible_casimirs(pi):
    """Three all-t Casimir pencils lie in the existing orbit/scale/t directions."""
    PX = s.Matrix([[-a, 1, 0], [-b, 0, 1]])
    PY = s.Matrix([[-c, 1, 0], [-d, 0, 1]])
    Q0 = s.Matrix([[0, 0, -1], [0, 1, 0], [-1, 0, 0]])
    qs = [a*c-b-d, a*c+a-b-d, a*c+a-b-d-1]
    # Pair order is (ab,ac,ad,bc,bd,cd).
    explicit = [[0, qs[0], a*qs[0], c*qs[0], (b+d)*qs[0], 0],
                [0, qs[1], a*qs[1], (c+1)*qs[1], (b+d)*qs[1], 0],
                [0, qs[2], a*qs[2], (c+1)*qs[2], (b+d+1)*qs[2], 0]]
    point = regular.dictionary(pi)
    derivative = regular.dictionary(pi.diff(t))
    casimirs = []
    for i, (e, f) in enumerate([(0, 0), (1, 0), (1, -1)]):
        Q = s.Matrix([[f, 0, -1], [e, 1, 0], [-1, 0, 0]])
        bilinear = (s.Matrix([[1, a, b]])*Q*s.Matrix([1, c, d]))[0]
        block = bilinear*PX*Q.inv().T*PY.T
        values = [0, block[0, 0], block[0, 1], block[1, 0], block[1, 1], 0]
        base.zero([x-y for x, y in zip(values, explicit[i])])
        casimir = s.zeros(4)
        for ij, value in zip(engine.PAIRS, values):
            casimir[ij], casimir[ij[::-1]] = value, -value
        sparse = regular.dictionary(casimir)
        engine.coordinates(sparse)
        zero_sparse(engine.jacobi(sparse))
        zero_sparse(engine.jacobi_derivative(point, sparse))
        casimirs.append(sparse)
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        bracket = engine.jacobi_derivative(casimirs[i], casimirs[j])
        assert any(s.expand(value) != 0
                   for pol in bracket.values() for value in pol.values())
    euler = engine.vector_sum([(1, engine.VX[1]),
                              (1, engine.VY[0]), (1, engine.VY[1])])
    zero_sparse(engine.sum_objects([(1, casimirs[0]), (1, point), (t, derivative),
                                    (1, engine.lie_derivative(euler, point))]))
    zero_sparse(engine.sum_objects([(1, casimirs[1]), (-1, casimirs[0]),
                    (-1, engine.lie_derivative(engine.VX[5], point))]))
    zero_sparse(engine.sum_objects([(1, casimirs[2]), (-1, casimirs[1]),
                    (1, engine.lie_derivative(engine.VX[3], point))]))
    at_one = regular.dictionary(pi.subs(t, 1))
    displayed = s.Matrix(engine.parameter_matrix(at_one, [at_one, derivative]))
    extended = s.Matrix.hstack(displayed,
                  *[s.Matrix(engine.coordinates(C)) for C in casimirs])
    exact_rank(extended, 16)
    print('All-t Casimir compatibility and explicit orbit/scale/t identities; '
          'three Casimirs add no tangent dimension: PASS', flush=True)

    # For x^t Q0 y, the dual-diagonal target matrix is -Q0^{-1} X^t Q0.
    E = lambda i, j: s.eye(3)[:, i]*s.eye(3)[j, :]
    matrices = [E(1, 1)-s.eye(3)/3, E(2, 2)-s.eye(3)/3,
                E(1, 0), E(2, 0), E(1, 2), E(2, 1), -E(0, 1), -E(0, 2)]
    diag = []
    for i, X in enumerate(matrices):
        Y = -Q0.inv()*X.T*Q0
        raw = Y*s.Matrix([1, c, d])
        target = {2: dict(s.Poly(s.expand(raw[1]-c*raw[0]), a, b, c, d).terms()),
                  3: dict(s.Poly(s.expand(raw[2]-d*raw[0]), a, b, c, d).terms())}
        target = {k: {ex: co for ex, co in pol.items() if co}
                  for k, pol in target.items()}
        diag.append(engine.vector_sum([(1, engine.VX[i]), (1, target)]))
    r = engine.sum_objects([(-1, engine.wedge(diag[0], diag[3])),
                            (-1, engine.wedge(diag[1], diag[3])),
                            (1, engine.wedge(diag[1], diag[5])),
                            (t, engine.wedge(diag[3], diag[5])),
                            (-1, engine.wedge(diag[3], diag[6]))])
    zero_sparse(engine.sum_objects([(1, point), (1, casimirs[0]), (-1, r)]))
    print('All-t explicit five-term dual-diagonal r representation: PASS', flush=True)


def main():
    pi = family()
    base.zero(base.jacobi(pi))
    known.global_coefficients(pi, (t,))
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    expected = (a*c-b-d)*(a*c+a-b-d)*(a*c+a-b-d-1)
    base.zero([pf-expected])
    # Each (1,1) factor is smooth: its 3x3 bilinear matrix is invertible.
    for e, f in [(0, 0), (1, 0), (1, -1)]:
        matrix = s.Matrix([[f, 0, -1], [e, 1, 0], [-1, 0, 0]])
        assert matrix.det() != 0
    print('Universal global Poisson family; three smooth (1,1) Pfaffian factors: PASS', flush=True)
    for value, expected_jacobi_rank in [(0, 64), (1, 67), (2, 67)]:
        point = regular.dictionary(pi.subs(t, value))
        vector = engine.coordinates(point)
        exact_rank(s.Matrix(8, 8, vector[10:74]), 8)
        J = s.Matrix(engine.derivative_matrix(point))
        exact_rank(J, expected_jacobi_rank)
        if value:
            derivative = regular.dictionary(pi.diff(t))
            orbit = s.Matrix(engine.parameter_matrix(point, []))
            scale = s.Matrix(engine.parameter_matrix(point, [point]))
            displayed = s.Matrix(engine.parameter_matrix(point, [point, derivative]))
            exact_rank(orbit, 14)
            exact_rank(scale, 15)
            exact_rank(displayed, 16)
            assert J*displayed == s.zeros(J.rows, displayed.cols)
        print(f't={value}: mixed8, full J{expected_jacobi_rank}'
              +(', orbit14/with scale15/with parameter16' if value else '')+': PASS', flush=True)
    compatible_casimirs(pi)
    print('All-t K_vee membership and the additional actual deformation are verified in check_product_concurrent_kernel_deformation.py.', flush=True)


if __name__ == '__main__':
    main()
