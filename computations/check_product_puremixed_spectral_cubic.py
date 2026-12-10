"""Exact algebra for high-rank pure-mixed spectral cubics.

2026-12-10 / v0.62. The manuscript proves bundle injectivity, associative
closure of every abelian two-plane, and the zero-cubic flag-variety argument.
This checker verifies local multiplication universally, the monopole cubic
with all parameters, both Casimir identifications, and the fixed-pure
rank-45 certificate used for membership of the whole same-Casimir pencil.
"""
from argparse import ArgumentParser

import sympy as s

import check_product as e
import check_product_casimir_components as casimir
from check_product_puremixed_rankthree import elementary
from check_product_puremixed_support_reduction import exact_rank

I = s.eye(3)
BASIS = [elementary(1, 1)-I/3, elementary(2, 2)-I/3,
         elementary(1, 0), elementary(2, 0), elementary(1, 2),
         elementary(2, 1), -elementary(0, 1), -elementary(0, 2)]
GRAM = s.Matrix([[s.trace(X*Y) for Y in BASIS] for X in BASIS])


def zero(matrix):
    assert all(s.expand(entry) == 0 for entry in matrix), matrix


def mixed_matrix(point):
    coefficients = e.coordinates(point)
    assert not any(coefficients[:10]+coefficients[74:])
    return s.Matrix(8, 8, coefficients[10:74])


def action(coefficients, matrix):
    coordinates = coefficients*s.Matrix([s.trace(B*matrix) for B in BASIS])
    return sum((c*B for c, B in zip(coordinates, BASIS)), s.zeros(3))


def local_multiplication():
    a, b, c, d, A, B, C = s.symbols('a b c d A B C')
    Mu = s.Matrix([[0, A, B], [1, a, -d], [0, b, -a]])
    Mv = s.Matrix([[0, B, C], [0, -d, c], [1, -a, d]])
    expected = s.Matrix([
        [0, -A*d-2*B*a-C*b, A*c+2*B*d+C*a],
        [0, B+a*d-b*c, C+2*a*c-2*d*d],
        [0, -A+2*a*a-2*b*d, -B-a*d+b*c]])
    zero(Mu*Mv-Mv*Mu-expected)
    scalar = {A: 2*(a*a-b*d), B: b*c-a*d, C: 2*(d*d-a*c)}
    zero(expected.subs(scalar))
    Mu, Mv = Mu.subs(scalar), Mv.subs(scalar)
    zero(Mu*Mu-2*(a*a-b*d)*I-a*Mu-b*Mv)
    zero(Mu*Mv-(b*c-a*d)*I+d*Mu+a*Mv)
    zero(Mv*Mv-2*(d*d-a*c)*I-c*Mu-d*Mv)
    x, y = s.symbols('x y')
    linear = s.Matrix([x, y])
    product = s.Matrix([a*x*x-2*d*x*y+c*y*y,
                        b*x*x-2*a*x*y+d*y*y])
    beta = s.det(s.Matrix.hstack(linear, product))
    assert s.expand(beta-(b*x**3-3*a*x*x*y+3*d*x*y*y-c*y**3)) == 0
    assert s.trace(Mu) == s.trace(Mv) == 0
    print('Trace-free cubic algebra: all four coefficients, associativity, '
          'multiplication matrices and binary cubic PASS')


def monopole_cubic():
    h, x, y, z, a, b = s.symbols('h x y z a b')
    matrices = [mixed_matrix(point) for point in e.monopole_family()]
    coefficients = sum((v*M for v, M in zip((h, x, y, z), matrices)),
                       s.zeros(8))
    p = s.Matrix([1, a, b])
    u, v = p*s.Matrix([[-a, 1, 0]]), p*s.Matrix([[-b, 0, 1]])
    U, V = action(coefficients, u), action(coefficients, v)
    A, B = (z-2*h*a*b-x*b)/3, h*a*a+x*a+y
    C, D = -h*b, h*(b*b+a)/3
    zero(U*V-V*U)
    zero(U*U-s.trace(U*U)*I/3-A*U-B*V)
    zero(U*V-s.trace(U*V)*I/3+D*U+A*V)
    zero(V*V-s.trace(V*V)*I/3-C*U-D*V)
    assert s.expand(s.trace(U*U)/3-2*(A*A-B*D)) == 0
    assert s.expand(s.trace(U*V)/3-(B*C-A*D)) == 0
    assert s.expand(s.trace(V*V)/3-2*(D*D-A*C)) == 0
    r, t, xi0, xi1, xi2 = s.symbols('r t xi0 xi1 xi2')
    cubic = h*xi0*xi0*xi1-x*xi0*xi1*xi1-h*xi0*xi2*xi2+y*xi1**3-z*xi1*xi1*xi2
    beta = B*r**3-3*A*r*r*t+3*D*r*t*t-C*t**3
    assert s.expand(beta-cubic.subs({xi0: -a*r-b*t, xi1: r, xi2: t})) == 0
    print('Monopole spectral cubic: every h,x,y,z and every affine point; '
          'three universal matrix products, scalar traces and ternary cubic PASS')


def casimir_types_and_membership(show=False):
    same, standard, cartan = casimir.standard_same_family()
    dual = casimir.standard_dual_family()[0]
    same_matrix, dual_matrix = mixed_matrix(same), mixed_matrix(dual)
    assert same_matrix*GRAM == s.eye(8)
    for matrix in BASIS:
        zero(action(same_matrix, matrix)-matrix)
        zero(action(dual_matrix, matrix)-matrix.T)
    assert not e.jacobi(same) and not e.jacobi(dual)
    q = e.sum_objects([(1, standard), (-1, cartan)])
    assert not e.jacobi(q) and not e.jacobi_derivative(same, q)
    mixed_matrix(q)
    point = e.sum_objects([(1, same), (1, q)])
    assert mixed_matrix(point).rank() == 5
    J0 = s.Matrix(e.derivative_matrix(point))[:, 10:74]
    assert J0.shape == (160, 64)
    certificate = e.rank_certificate(J0.tolist())
    assert certificate[0] == 45 and certificate[3] == 50
    assert exact_rank(J0) == 45
    if show:
        print('Same-Casimir boundary fixed-pure J0 certificate:', certificate)
    print('Same/dual Casimir operators are identity/transpose; pure pencil '
          'Jacobi and rank-five boundary J0 QQ45, minor50 mod101 PASS')
    print('Whole-pencil membership uses the manuscript: known boundary in M, '
          'dim M=19, fixed-pure smoothness, irreducibility and closedness.')


def one_half_counterexample():
    """Target transpose preserves one half but need not preserve the other."""
    family = e.monopole_family()
    point = e.sum_objects([(1, family[0]), (1, family[2])])
    coefficients = mixed_matrix(point)
    assert coefficients.det() == 1 and not e.jacobi(point)
    a, b = s.symbols('a b')
    p = s.Matrix([1, a, b])
    u, v = p*s.Matrix([[-a, 1, 0]]), p*s.Matrix([[-b, 0, 1]])
    U, V = action(coefficients, u).T, action(coefficients, v).T
    zero(U*V-V*U)
    # (transpose o R)^dagger = R^dagger o transpose.
    X = action(coefficients.T, elementary(1, 0))
    Y = action(coefficients.T, elementary(2, 0))
    assert X == -elementary(1, 2)
    assert Y == s.diag(1, 1, -2)/3
    assert X*Y-Y*X == elementary(1, 2)
    print('One-half counterexample: invertible target transpose of M(1,0,1,0), '
          'first half identically zero, opposite commutator E12 nonzero PASS')


def main(show=False):
    local_multiplication()
    monopole_cubic()
    casimir_types_and_membership(show)
    one_half_counterexample()
    print('PASS: high-rank pure-mixed spectral cubic exact algebra. '
          'Arbitrary-support and zero-cubic classification are geometric proofs.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
