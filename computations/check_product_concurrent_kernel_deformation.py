"""An all-parameter deformation of the concurrent common-kernel family.

2026-12-10 / v0.66. Python 3 + SymPy; no generated inputs.
The explicit two-parameter polynomial family specializes to pi_t and,
away from epsilon=0, is an actual conjugate of the dual standard-r family.
Hence every pi_t lies in K_vee. At t=1,2 the new direction integrates the
missing seventeenth tangent direction; no smoothness claim is made at t=0.
"""
import argparse
from itertools import combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_concurrent_common_kernel_input as original
import check_product_casimir_components as casimir

base, regular, engine = original.base, original.regular, original.engine
a, b, c, d = base.coords
t = original.t
epsilon = s.symbols('epsilon')
E = base.E
H0 = s.diag(2, -1, -1)/3
H2 = s.diag(1, -2, 1)/3
Q0 = s.Matrix([[0, 0, -1], [0, 1, 0], [-1, 0, 0]])
g = s.eye(3)+E(0, 1)
R_terms = [(E(0, 2), E(2, 0)), (E(0, 1), E(1, 0)),
           (E(2, 1), E(1, 2))]


def field(X):
    """The dual-diagonal field preserving the pairing x^t Q0 y."""
    first = X*s.Matrix([1, a, b])
    second = -Q0.inv()*X.T*Q0*s.Matrix([1, c, d])
    return s.Matrix([first[1]-a*first[0], first[2]-b*first[0],
                     second[1]-c*second[0], second[2]-d*second[0]])


def acted_wedge(X, Y):
    xx, yy = field(g*X*g.inv()), field(g*Y*g.inv())
    return (xx*yy.T-yy*xx.T).applyfunc(s.expand)


def family():
    R = sum((acted_wedge(X, Y) for X, Y in R_terms), s.zeros(4))
    H = acted_wedge(H0, H2)
    W = acted_wedge(H0, E(2, 1))+acted_wedge(H2, E(2, 0))
    return (original.family()+epsilon*(R+H-2*t*W)
            -4*t*epsilon**2*H).applyfunc(s.expand)


def lie_algebra_identity():
    """Check the rational conjugacy in wedge^2 sl3 before taking its action."""
    matrix_basis = [H0, H2, E(0, 1), E(0, 2), E(1, 0), E(1, 2),
                    E(2, 0), E(2, 1)]
    columns = s.Matrix.hstack(*[M.reshape(9, 1) for M in matrix_basis])
    pairs = list(combinations(range(8), 2))

    def wedge(X, Y):
        xx = columns.gauss_jordan_solve(X.reshape(9, 1))[0]
        yy = columns.gauss_jordan_solve(Y.reshape(9, 1))[0]
        return s.Matrix([s.expand(xx[i]*yy[j]-xx[j]*yy[i]) for i, j in pairs])

    e = s.symbols('e', nonzero=True)
    ge = s.eye(3)-(E(2, 0)+E(2, 1))/(2*e)
    Ad = lambda X: (ge*X*ge.inv()).applyfunc(s.expand)
    R = sum((wedge(X, Y) for X, Y in R_terms), s.zeros(28, 1))
    H = wedge(H0, H2)
    limit = wedge(H0, E(2, 0))+wedge(H2, E(2, 1))+t*wedge(E(2, 0), E(2, 1))
    W = wedge(H0, E(2, 1))+wedge(H2, E(2, 0))
    lhs = e*sum((wedge(Ad(X), Ad(Y)) for X, Y in R_terms), s.zeros(28, 1))
    lhs += (e-4*t*e**2)*wedge(Ad(H0), Ad(H2))
    base.zero(lhs-limit-e*(R+H-2*t*W)+4*t*e**2*H)
    # The standard family in the manuscript uses (X0,X1)=(-H2,H2-H0).
    # The permutation (1 2) changes r_standard to R and X0 wedge X1 to H.
    permutation = s.Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
    perm = lambda X: permutation*X*permutation.inv()
    standard_terms = [(E(0, 1), E(1, 0)), (E(0, 2), E(2, 0)),
                      (E(1, 2), E(2, 1))]
    base.zero(R-sum((wedge(perm(X), perm(Y)) for X, Y in standard_terms), s.zeros(28, 1)))
    base.zero(H-wedge(perm(-H2), perm(H2-H0)))
    # The original five-term r_t is Ad_g(limit), with the same parameter t.
    Adg = lambda X: g*X*g.inv()
    transformed_limit = wedge(Adg(H0), Adg(E(2, 0)))
    transformed_limit += wedge(Adg(H2), Adg(E(2, 1)))
    transformed_limit += t*wedge(Adg(E(2, 0)), Adg(E(2, 1)))
    expected = (wedge(H0, E(2, 0))+wedge(H2-H0, E(2, 1))
                +wedge(E(2, 0), E(0, 1))+t*wedge(E(2, 0), E(2, 1)))
    base.zero(transformed_limit-expected)
    print('Exact wedge^2 sl3 conjugacy, Weyl permutation and all-t limit: PASS', flush=True)


def casimir_transport():
    """Identify C_Q0 as an actual target projective transform of C_I."""
    source = casimir.standard_dual_family()[0]
    pi = s.zeros(4)
    for ij, polynomial in source.items():
        pi[ij] = sum(co*s.prod(v**k for v, k in zip(base.coords, exponent))
                     for exponent, co in polynomial.items())
        pi[ij[::-1]] = -pi[ij]
    # Target y -> Q0^{-1} y. This involution is (c,d)->(-c/d,1/d).
    phi = s.Matrix([a, b, -c/d, 1/d])
    derivative = phi.jacobian(base.coords)
    moved = (derivative*pi*derivative.T).subs(
        {c: -c/d, d: 1/d}, simultaneous=True).applyfunc(s.cancel)
    q0 = a*c-b-d
    C0 = s.zeros(4)
    for ij, value in zip(engine.PAIRS, [0, q0, a*q0, c*q0, (b+d)*q0, 0]):
        C0[ij], C0[ij[::-1]] = value, -value
    base.zero(moved-C0)
    rt = (acted_wedge(H0, E(2, 0))+acted_wedge(H2, E(2, 1))
          +t*acted_wedge(E(2, 0), E(2, 1)))
    base.zero(original.family()+C0-rt)
    print('Actual dual-Casimir projective transport and six-coordinate pi_t identity: PASS', flush=True)


def rank_data(pi, show=False):
    for value in [1, 2]:
        point = regular.dictionary(original.family().subs(t, value))
        dt = regular.dictionary(original.family().diff(t))
        de = regular.dictionary(pi.diff(epsilon).subs({epsilon: 0, t: value}))
        J = s.Matrix(engine.derivative_matrix(point))
        D = s.Matrix(engine.parameter_matrix(point, [point, dt, de]))
        assert J*D == s.zeros(J.rows, D.cols)
        for M, expected in [(J, 67), (D, 17)]:
            assert DomainMatrix.from_Matrix(M).convert_to(s.QQ).rank() == expected
        certificates = []
        for M in [J, D]:
            denominator = s.ilcm(*[s.denom(q) for q in M])
            integers = [[int(denominator*q) for q in row] for row in M.tolist()]
            certificates.append(engine.rank_certificate(integers))
        assert [cert[0] for cert in certificates] == [67, 17]
        print(f't={value}: full J67, actual group/scale/t/epsilon family17; '
              f'minors {[cert[3] for cert in certificates]}: PASS', flush=True)
        if show:
            print('certificate rows/columns:', [(cert[1], cert[2]) for cert in certificates])


def main(show=False):
    lie_algebra_identity()
    casimir_transport()
    pi = family()
    base.zero(pi.subs(epsilon, 0)-original.family())
    base.zero(base.jacobi(pi))
    original.known.global_coefficients(pi, (epsilon, t))
    expected_A = -a*(a-1)*(2*b*epsilon+1)*(2*epsilon*t-1)
    expected_B = -t*(2*d*epsilon-1)*(2*c*epsilon-2*d*epsilon+1)
    base.zero([pi[0, 1]-expected_A, pi[2, 3]-expected_B])
    print('Universal two-parameter global Poisson family and both pure factorizations: PASS', flush=True)
    rank_data(pi, show)
    print('All pi_t lie in K_vee; pi_1 and pi_2 are smooth points of that component: PASS', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
