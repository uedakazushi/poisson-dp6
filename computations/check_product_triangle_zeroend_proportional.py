"""Two zero endpoints: square-zero pair normal forms and proportional pair.

2026-12-10 / v0.58. Full A0, H, Q, S and all ten second-pure coefficients
are retained before the necessary linear reductions. Geometry of the five
normal forms is proved by basis choices in the manuscript. No transpose is
used as a Poisson symmetry, and the nonzero scalar kappa is not normalized.
"""
import sympy as s

import check_product_triangle_regular_nontriangular as reg

E, zero, comm = reg.E, reg.zero, reg.comm
c, d = reg.c, reg.d
F = E(0, 2)
D = s.diag(s.Rational(2, 3), -s.Rational(1, 3), -s.Rational(1, 3))
kappa = s.symbols('kappa', nonzero=True)


def pair_representatives():
    """Check the product patterns used in the geometric classification."""
    for K in [E(1, 0), E(2, 1), E(0, 1), E(1, 2), kappa*F]:
        zero(K**2)
        zero([s.trace(F*K)])
        assert K.rank() == 1
    zero(F*E(1, 0)); zero(E(1, 0)*F-E(1, 2))
    zero(E(2, 1)*F); zero(F*E(2, 1)-E(0, 1))
    for K in [E(0, 1), E(1, 2), kappa*F]:
        zero(F*K); zero(K*F)
    print('Five actual-basis pair representatives and product patterns: PASS')


def proportional_pair():
    av, hv, qv, sv = [s.symbols(prefix+'0:8') for prefix in ('a', 'h', 'q', 's')]
    A, H, Q, S = [reg.matrix(v) for v in (av, hv, qv, sv)]
    bv = s.symbols('b0:10')
    B = sum(x*y for x, y in zip(bv, reg.base.monomials))
    matrices = [A, H, F, Q, s.zeros(3), S, kappa*F, s.zeros(3)]
    ff, tt = reg.flat(matrices), reg.cubics(matrices, B)
    zero(ff[2, 1]/kappa-ff[0, 1]-(2*F-comm(A, F)))
    zero(ff[3, 0]/kappa-comm(S, F))
    zero(ff[1, 0]-ff[3, 0]/kappa-(comm(Q, A)-Q))
    zero(ff[2, 0]-kappa*ff[0, 0]-(comm(S, A)-S))
    zero(ff[1, 1]-comm(H, A))
    zero([tt[2]+tt[6]/kappa-2*reg.lie(F, B),
          tt[6]/kappa-tt[2]-2*reg.wedge(A, F),
          tt[0]-reg.lie(A, B)])

    # The full eighteen-variable affine linear system: six free coefficients.
    equations = list(comm(A, F)-2*F)
    equations += reg.cubic_coefficients([reg.wedge(A, F), reg.lie(F, B)])
    coefficient, rhs = s.linear_eq_to_matrix(equations, av+bv)
    assert coefficient.rank() == 12
    solution = next(iter(s.linsolve(equations, av+bv)))
    rule = dict(zip(av+bv, solution))
    expected_A = 2*D+av[1]*E(0, 1)+av[2]*F
    expected_B = bv[3]*d**3+bv[6]*c*d*d+bv[8]*c*c*d+bv[9]*c**3
    zero(A.subs(rule)-expected_A)
    zero([B.subs(rule)-expected_B])
    assert set().union(*(x.free_symbols for x in solution)) == {
        av[1], av[2], bv[3], bv[6], bv[8], bv[9]}

    # An actual target conjugation, preserving both ordered endpoints.
    Z = (av[1]*E(0, 1)+av[2]*F)/2
    g, inverse = s.eye(3)+Z, s.eye(3)-Z
    zero(Z**2); zero(g*inverse-s.eye(3))
    zero(g*expected_A*inverse-2*D)
    zero(g*F*inverse-F); zero(g*(kappa*F)*inverse-kappa*F)

    # No exceptional eigenvalue is divided out: this constant determinant is 9.
    operator = s.linear_eq_to_matrix(list(comm(2*D, Q)+Q), qv)[0]
    assert operator[list(range(8)), :].det() == 9
    zero([reg.lie(2*D, expected_B)+2*expected_B])

    # All H coefficients: the commuting grading has exactly two parameters.
    grading = list(comm(H, F)-F)+list(comm(H, 2*D))
    coefficient, rhs = s.linear_eq_to_matrix(grading, hv)
    assert coefficient.rank() == 6
    solution = next(iter(s.linsolve(grading, hv)))
    hh, zz = s.symbols('hh zz')
    expected_H = s.Matrix([[hh+1, 0, 0], [0, -2*hh-1, zz], [0, 0, hh]])
    zero(H.subs(dict(zip(hv, solution))).subs({hv[4]: -2*hh-1, hv[5]: zz})-expected_H)

    # Sufficiency is checked in every parameter, not only at a sample point.
    normal = [2*D, expected_H, F, s.zeros(3), s.zeros(3), s.zeros(3),
              kappa*F, s.zeros(3)]
    zero([x for mat in reg.flat(normal).values() for x in mat])
    zero(reg.cubics(normal, s.Integer(0)))
    print('Full proportional-pair reduction, actual conjugation, Q=S=B=0 and all-parameter Jacobi: PASS')


if __name__ == '__main__':
    pair_representatives()
    proportional_pair()
