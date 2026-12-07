#!/usr/bin/env python3
"""2026-12-08 / v0.42: the last common-image orbit lies in B^triangle.

An actual rational Poisson curve through Xi_0 is identified, in all global
coefficients, with the already certified B^triangle family away from one
parameter value.  The membership proof does not use a tangent-cone guess or
a uniqueness assertion at the singular point Xi_0.
"""
from argparse import ArgumentParser

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product_doubleline_image_local as local
import check_product_doubleline_image_membership as membership
import check_product_triangle_minimal_affine as triangle

engine = membership.engine
a, b, c, d = membership.base.coords


def matrix(vector):
    return membership.matrix(engine.sum_objects(zip(vector, engine.BASIS)))


def push(pi, forward, inverse):
    """Cancel before substitution to keep the universal identities small."""
    derivative = s.Matrix(forward).jacobian((a, b, c, d))
    raw = (derivative*pi*derivative.T).applyfunc(s.cancel)
    return raw.subs(dict(zip((a, b, c, d), inverse)),
                    simultaneous=True).applyfunc(s.cancel)


def zero(expressions):
    assert all(s.cancel(q) == 0 for q in expressions)


def curve():
    """Return Gamma_k and its parameter; Gamma_0=Xi_0, poles at k=1,-2."""
    vector, F, x, y, k = local.plus_family()
    value = 2*k/((k+2)*(k-1))
    assert s.cancel(F.subs({x: value, y: 0})) == 0
    return matrix(vector.subs({x: value, y: 0})).applyfunc(s.cancel), k


def run(show=False):
    # An independent affine Jacobi expansion audits the entire actual surface.
    vector, F, x, y, k = local.plus_family()
    pi = matrix(vector)
    ideal = s.groebner([F], k, y, x, domain=s.QQ)
    for polynomial in membership.base.jacobi(pi):
        for coefficient in s.Poly(s.expand(polynomial), a, b, c, d).coeffs():
            assert ideal.reduce(coefficient)[1] == 0
    zero(pi.subs({x: 0, y: 0, k: 0})
         -membership.matrix(local.point_dictionary()))
    assert s.expand(F-((k-1)*(y+x*(k+2))-2*k)) == 0
    print('Actual global surface: all affine Jacobi coefficients vanish modulo F; origin Xi_0 PASS',
          flush=True)

    gamma, k = curve()
    delta = (k-1)*(k+2)
    denominator = 2*k*(c-d)+delta
    forward = [k+2-4*k*b, -k*a+k*b-1,
               2*k*c/denominator, (2*k*(c-d)-delta)/denominator]
    inverse = [(k-2-a-4*b)/(4*k), (k+2-a)/(4*k),
               delta*c/(k*(1-d)), delta*(2*c-1-d)/(2*k*(1-d))]
    normal = membership.six([
        a*b, -a*c/k, (k-1)*(a*d+k+2)/k,
        -(a*d+8*b*c+k+2)/(8*k), b*d, -c*d/k])
    zero(delta*push(gamma, forward, inverse)/(4*k*k)-normal)
    # These determinant checks ensure genuine projective automorphisms on both factors.
    source = s.Matrix([[1, 0, 0], [k+2, 0, -4*k], [-1, -k, k]])
    target = s.Matrix([[delta, 2*k, -2*k], [0, 2*k, 0], [-delta, 2*k, -2*k]])
    assert s.factor(source.det()) == -4*k*k
    assert s.factor(target.det()) == -8*k*k*(k-1)*(k+2)
    print('Universal normalization of Gamma_k to the triangle chart PASS', flush=True)

    standard = triangle.family((k+1)/k, (k-1)/k, (k+2)/(8*k))
    forward = [-delta*b/k, a, d/c, 1/c]
    inverse = [b, -k*a/delta, 1/d, c/d]
    zero(-push(standard, forward, inverse)-normal)
    zero(gamma.subs(k, 0)-membership.matrix(local.point_dictionary()))
    print('For k != 0,1,-2, Gamma_k is exactly in B^triangle; Gamma_0=Xi_0 PASS',
          flush=True)

    # A small rational point also provides an independently reproducible full-J check.
    omega = normal.subs(k, -1)
    zero(omega-membership.six([
        a*b, a*c, 2*a*d+2, b*c+(a*d+1)/8, b*d, c*d]))
    point = membership.regular.dictionary(8*omega)
    assert not engine.jacobi(point)
    J = engine.derivative_matrix(point)
    certificate = engine.rank_certificate(J)
    assert certificate[0] == 67 and certificate[3] == 97
    assert DomainMatrix.from_Matrix(s.Matrix(J)).convert_to(s.QQ).rank() == 67
    assert s.Matrix(8, 8, engine.coordinates(point)[10:74]).rank() == 5
    print('8 Omega: full Jacobi rank67, minor97 mod101, mixed rank5 PASS', flush=True)
    if show:
        print(' J rows:', certificate[1], '\n J columns:', certificate[2], flush=True)
    print('PASS: Xi_0 and the entire K_{1,1} family belong to the existing B^triangle component.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    run(parser.parse_args().certificates)
