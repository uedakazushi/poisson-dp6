"""Noncommuting square-zero pairs cannot occur with R=L=0.

2026-12-10 / v0.58. For K=E10 and K=E21, retain all eight A0 entries,
all ten second-pure entries, and all eight H entries. The two cubic
equations have constant rank 12 and the grading equations constant rank 7.
Two curvature entries then give a nonzero constant coefficient of T0.
No variable is divided by and no condition is imposed on Q or S.
"""

import sympy as s

import check_product_triangle_regular_nontriangular as shared

E, zero, comm = shared.E, shared.zero, shared.comm
c, d = shared.c, shared.d
F = E(0, 2)
x, y, z, t, v, w, h = s.symbols('x y z t v w h')


def normal_forms(kind):
    """The full solutions of T2=T6=0 and both H grading equations."""
    if kind == (1, 0):
        A = s.Matrix([[-t/3, -2*w, -v],
                      [-2*x, -t/3, -y], [0, 0, 2*t/3]])
        B = d*(x+y*d+z*d*d+t*c+v*c*d+w*c*c)
        H = s.Matrix([[s.Rational(2, 3), -2*w, -v],
                      [0, -s.Rational(1, 3), h],
                      [0, 0, -s.Rational(1, 3)]])
        free_indices, free_h = [1, 2, 3, 5, 6, 8], 5
    elif kind == (2, 1):
        A = s.Matrix([[t/3, v, 2*z],
                      [0, -2*t/3, 0], [2*x, y, t/3]])
        B = c*(x+t*d+z*d*d+y*c+v*c*d+w*c*c)
        H = s.Matrix([[(t+1)/3, h, 2*z],
                      [0, (1-2*t)/3, 0], [0, 0, (t-2)/3]])
        free_indices, free_h = [4, 7, 6, 5, 8, 9], 1
    else:
        raise ValueError(kind)
    return A, H, B, free_indices, free_h


def full_linear_reduction(kind):
    K = E(*kind)
    av, bv, hv = s.symbols('a0:8'), s.symbols('b0:10'), s.symbols('h0:8')
    arbitrary_A, arbitrary_H = shared.matrix(av), shared.matrix(hv)
    arbitrary_B = sum(co*mono for co, mono in zip(bv, shared.base.monomials))
    equations = shared.cubic_coefficients([
        shared.lie(F, arbitrary_B)-shared.wedge(arbitrary_A, F),
        shared.lie(K, arbitrary_B)+shared.wedge(arbitrary_A, K)])
    coefficient, rhs = s.linear_eq_to_matrix(equations, av+bv)
    assert not coefficient.free_symbols
    zero(rhs)
    assert coefficient.rank() == 12
    solution = next(iter(s.linsolve(equations, av+bv)))
    A, H, B, free_indices, free_h = normal_forms(kind)
    parameters = dict(zip([bv[i] for i in free_indices], (x, y, z, t, v, w)))
    rule = dict(zip(av+bv, solution))
    zero(arbitrary_A.subs(rule).subs(parameters)-A)
    zero([arbitrary_B.subs(rule).subs(parameters)-B])
    assert len(set().union(*(entry.free_symbols for entry in solution))) == 6

    equations = list(comm(arbitrary_H, F)-F)
    equations += list(comm(arbitrary_H-A, K)+K)
    coefficient, rhs = s.linear_eq_to_matrix(equations, hv)
    assert not coefficient.free_symbols
    assert coefficient.rank() == 7
    solution = next(iter(s.linsolve(equations, hv)))
    rule = dict(zip(hv, solution))
    zero(arbitrary_H.subs(rule).subs(hv[free_h], h)-H)
    zero(comm(H, F)-F)
    zero(comm(H-A, K)+K)
    print(f'K=E{kind[0]}{kind[1]}: full 18-coefficient rank-12 cubic solution and rank-7 H grading: PASS')
    return A, H, B, K


def constant_obstruction(kind):
    A, H, B, K = full_linear_reduction(kind)
    curvature = comm(H, A)+comm(K, F)
    T0 = shared.lie(A, B)+2*shared.wedge(F, K)
    if kind == (1, 0):
        zero([curvature[1, 0]-2*x, curvature[0, 1]+2*w])
        reduced = s.expand(T0.subs({x: 0, w: 0}))
        zero([reduced-2*d*d-2*(t*z-v*y)*d**3])
        assert s.Poly(reduced, c, d).coeff_monomial(d*d) == 2
    else:
        zero([curvature[2, 0]+2*x, curvature[0, 2]-2*z])
        reduced = s.expand(T0.subs({x: 0, z: 0}))
        zero([reduced+2*c*c*d-2*(v*y-t*w)*c**3])
        assert s.Poly(reduced, c, d).coeff_monomial(c*c*d) == -2
    print(f'K=E{kind[0]}{kind[1]}: two curvature coefficients force a nonzero constant coefficient of T0: PASS')


def main():
    for kind in [(1, 0), (2, 1)]:
        constant_obstruction(kind)
    print('Both noncommuting square-zero normal forms with R=L=0 are impossible: PASS')


if __name__ == '__main__':
    main()
