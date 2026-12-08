"""Nonzero transverse coefficient in the minimal double-line residue.

2026-12-08 / v0.45.  Python 3 + SymPy; exact arithmetic over QQ.
Checks the complete seven-parameter coordinate identity, a universal
four-parameter global Poisson family, its Pfaffian, and full 84-variable
Jacobi / actual-family certificates for the two exchanged components.
No local-ring claim is made at the e=0 boundary.
"""
import argparse

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product_doubleline_log_general as previous

base, engine, regular = previous.base, previous.engine, previous.regular
a, b, c, d = base.coords
mu, beta, t, e = s.symbols('mu beta t e')
PARAMETERS = (mu, beta, t, e)


def family():
    return previous.six([
        a*(1+t*e*a), e*a, a,
        d-b-beta+t*(1+e)*a*c,
        mu*(d-b)+t*a*((mu+1)*c+beta), beta])


def swap(pi):
    permutation = (2, 3, 0, 1)
    changed = pi.subs({a: c, b: d, c: a, d: b}, simultaneous=True)
    return changed.extract(permutation, permutation)


def exact_rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def check_normalization():
    nu = s.symbols('nu', nonzero=True)
    ell, q0, q1, t0, t1 = s.symbols('ell q0 q1 t0 t1')
    Q, T = q0+q1*c, t0+t1*c
    R = (beta*(q1+ell)+ell*Q)/nu
    W = (beta*t1+(1+ell)*T)/nu
    original = previous.six([
        a, 0, a, Q+nu*(d-b)+a*T,
        R+ell*(d-b)+a*W, beta])
    phi = s.Matrix([a, nu*b-t0*a, c, nu*d+q1*c+q0+beta])
    jac = phi.jacobian(base.coords)
    inverse = {b: (b+t0*a)/nu, d: (d-q1*c-q0-beta)/nu}
    moved = ((jac*original*jac.T)/nu).subs(inverse, simultaneous=True)
    expected = family().subs({e: 0, mu: q1+ell, t: t1})
    base.zero(moved-expected)
    source = s.Matrix([[1, 0, 0], [0, 1, 0], [0, -t0, nu]])
    target = s.Matrix([[1, 0, 0], [0, 1, 0], [q0+beta, q1, nu]])
    assert source.det() == target.det() == nu
    base.zero(phi.subs(inverse, simultaneous=True)-s.Matrix(base.coords))
    print('All seven parameters: exact product-projective normalization; '
          'only nu is inverted: PASS')


def check_universal():
    pi = family()
    base.zero(base.jacobi(pi))
    previous.globality(pi, PARAMETERS)
    base.zero(base.jacobi(swap(pi)))
    previous.globality(swap(pi), PARAMETERS)
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    base.zero([pf-a*(1-e*mu)*(d-b+t*a*c)])

    # Uniform mixed-rank upper bound, including all zero parameters.
    # Only these four source fields occur: a*d_a, d_b, b*d_b, a*d_b.
    matrix = s.Matrix(8, 8, engine.coordinates(regular.dictionary(pi))[10:74])
    assert all(matrix[i, j] == 0 for i in (2, 4, 6, 7) for j in range(8))
    active = [i for i in range(8) if any(matrix[i, j] != 0 for j in range(8))]
    assert active == [0, 1, 3, 5]
    print('Universal Jacobi, both global 84-coordinate expansions, '
          'Pfaffian, and mixed rank <=4: PASS')


def certify(show=False):
    pi = family()
    rule = {mu: 2, beta: 1, t: 1, e: 1}
    for name, value in [('x', pi), ('y', swap(pi))]:
        point = regular.dictionary(value.subs(rule))
        directions = [regular.dictionary(value.diff(z).subs(rule))
                      for z in PARAMETERS]
        jac = engine.derivative_matrix(point)
        actual = engine.parameter_matrix(point, directions+[point])
        J, D = s.Matrix(jac), s.Matrix(actual)
        assert J*D == s.zeros(J.rows, D.cols)
        assert exact_rank(J) == 67 and exact_rank(D) == 17
        mixed = s.Matrix(8, 8, engine.coordinates(point)[10:74])
        assert exact_rank(mixed) == 4
        for kind, matrix, wanted in [('J', jac, 67), ('D', actual, 17),
                                     ('mixed', mixed.tolist(), 4)]:
            r, rows, cols, determinant = engine.rank_certificate(matrix)
            assert r == wanted
            print(name, kind, 'exact rank', r, 'minor mod101', determinant)
            if show:
                print(' rows =', rows)
                print(' cols =', cols)
        print(name, 'full Jacobi * actual-family differential = 0: PASS')


def main(show=False):
    check_normalization()
    check_universal()
    certify(show)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
