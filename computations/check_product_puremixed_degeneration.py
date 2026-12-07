"""All eight pure mixed rank-three families degenerate from the ss family.

2026-12-07 / v0.36. Exact polynomial identities over QQ, using SymPy.
The manuscript proves closure membership and the 15-dimensional stratum.
No inference of a full Poisson component is made from these checks alone.
"""
from itertools import product

import sympy as s

import check_product_puremixed_rankthree as pm

t, k = s.symbols('t k')
Z, P, Q, H, C = pm.Z, pm.P, pm.Q, pm.H, pm.C
Cprime = s.diag(1, -2, 1)
I = s.eye(3)


def conjugate(g, value):
    return (g * value * g.inv()).applyfunc(s.cancel)


def check_conjugations():
    g = I - Q / (3*t)
    pm.zero(conjugate(g, Q+t*H) - t*H)
    pm.zero(conjugate(g, Z) - Z)
    pm.zero(conjugate(g, P) - P - Z/(3*t))

    g = I - Z / (3*t)
    pm.zero(conjugate(g, Z+t*C) - t*C)
    pm.zero(conjugate(g, H) - H)
    pm.zero(conjugate(g, Q) - Q)
    swap12 = s.Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
    pm.zero(conjugate(swap12, H) + pm.D)
    pm.zero(conjugate(swap12, Q) - pm.elementary(1, 2))
    pm.zero(conjugate(swap12, C) - C)

    g = I + Z / (3*t)
    pm.zero(conjugate(g, Z+t*Cprime) - t*Cprime)
    pm.zero(conjugate(g, H) - H)
    pm.zero(conjugate(g, P) - P)
    swap01 = s.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    pm.zero(conjugate(swap01, Cprime) - C)
    pm.zero(conjugate(swap01, P) - pm.elementary(1, 2))
    pm.zero(conjugate(swap01, H) - pm.D + C)
    print('Exact conjugations n -> a, b -> s, and moving-centre a -> s: PASS')


def check_constant_matrix_families():
    for group, matrix in ((('n', 'a'), pm.INSIDE),
                          (('b', 's'), pm.OUTSIDE)):
        for left, right in product(group, repeat=2):
            def deform(name):
                if name == 'n':
                    return (Z, P, Q+t*H)
                if name == 'b':
                    return (H, Q, Z+t*C)
                return pm.SUPPORTS[name]
            bivector = pm.pure_tensor(deform(left), deform(right), matrix)
            pm.check_jacobi(bivector)
            original = pm.pure_tensor(pm.SUPPORTS[left], pm.SUPPORTS[right], matrix)
            pm.zero(bivector.subs(t, 0) - original)
            print(left+right+': universal Jacobi and exact special fibre PASS')


def check_aa_to_ss():
    alpha, beta, gamma, delta = pm.alpha, pm.beta, pm.gamma, pm.delta
    tau, sigma = pm.tau, pm.sigma
    left_t, right_t = sigma*k, tau*k
    left = (Z+left_t*Cprime, P, H)
    right = (Z+right_t*Cprime, P, H)
    matrix = s.Matrix([[alpha, beta, tau],
                       [gamma, delta, tau*gamma*k],
                       [sigma, sigma*beta*k, sigma*tau*k]])
    expected = -sigma*tau*(1-alpha*k)*(delta-beta*gamma*k)
    assert s.expand(matrix.det() - expected) == 0
    left_ann, right_ann = s.Matrix([-left_t, 0, 1]), s.Matrix([-right_t, 0, 1])
    pm.zero((matrix*right_ann)[1:, :])
    pm.zero((matrix.T*left_ann)[1:, :])
    for parameter, basis in ((left_t, left), (right_t, right)):
        pm.zero(pm.bracket(basis[0], basis[1]))
        pm.zero(pm.bracket(basis[0], basis[2]))
        wedge = s.det(s.Matrix.hstack(pm.field(P, pm.a, pm.b),
                                     pm.field(basis[0]+parameter*H, pm.a, pm.b)))
        assert s.expand(wedge) == 0
    bivector = pm.pure_tensor(left, right, matrix)
    pm.check_jacobi(bivector)
    pm.zero(bivector.subs(k, 0) - pm.pure_tensor(
        pm.SUPPORTS['a'], pm.SUPPORTS['a'], pm.INSIDE))
    print('aa -> ss: all parameters, exact Jacobi, determinant and special fibre PASS')


def check_normalizer():
    r = s.symbols('r:8')
    m = s.Matrix([[r[0], r[1], r[2]], [r[3], r[4], r[5]],
                  [r[6], r[7], -r[0]-r[4]]])
    # The normal form s consists of arbitrary diagonal traceless matrices
    # and the root space E12. Its normalizer has dimension three.
    forbidden = [(i, j) for i in range(3) for j in range(3)
                 if i != j and (i, j) != (1, 2)]
    equations = [pm.bracket(m, v)[i, j] for v in pm.SUPPORTS['s']
                 for i, j in forbidden]
    matrix, rhs = s.linear_eq_to_matrix(equations, r)
    assert rhs == s.zeros(len(equations), 1)
    assert matrix.rank() == 5
    print('Normalizer dimension 3; support orbit dimensions 5+5 and tensor fibre 5: PASS')


if __name__ == '__main__':
    check_conjugations()
    check_constant_matrix_families()
    check_aa_to_ss()
    check_normalizer()
    print('PASS: every pure mixed rank-three rank-four structure is in the ss closure.')
