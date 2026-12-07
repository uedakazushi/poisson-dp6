#!/usr/bin/env python3
"""2026-12-08 / v0.42: Xi_0, genuine initial equations, and actual lifts.

Exact QQ certificates in all 84 global coordinates.  The reduced support of
the computed initial equations is an upper bound for the full tangent cone,
not an asserted equality.  An irreducible rational surface of actual global
Poisson structures proves local dimension 17 and gives two smooth formal
branches.  Exhaustion of the formal branches is not claimed.

Default: all checks, including degree four (about one minute).
--degree 3 skips the optional stronger degree-four tangent-cone bound.
"""
import argparse
from itertools import combinations_with_replacement
import sympy as s
import check_product as engine
import check_product_doubleline_image_membership as membership
from check_product_triangle_zero_lifting import (
    bivector, jacobi_vector, normalize, rank, zero,
)

# Twice each quotient direction, in the common zero-based 84-coordinate basis.
TWICE_ENTRIES = (
    {0: 1, 4: 1, 13: -1, 15: -2, 21: -1, 30: -1, 34: 1, 42: 2},
    {0: 2, 4: 2, 13: -2, 15: -4, 21: -2, 23: -2,
     30: -2, 33: 2, 34: 2, 40: -2, 43: 2},
    {1: -6, 10: -4, 18: -2, 27: -2, 32: -2, 39: 2, 41: 2, 46: 2},
    {1: -1, 10: -2, 27: -1, 39: 1, 47: 2},
    {0: -1, 4: 3, 13: -1, 14: -2, 21: -1, 22: -2,
     30: 5, 33: -2, 34: -1, 40: 2, 50: 2, 51: 2, 76: 2},
    {1: 21, 5: 6, 10: 16, 11: 2, 16: 2, 18: 8, 19: 4,
     24: 2, 27: 9, 32: 8, 39: -7, 41: -4, 49: -2, 55: -2,
     57: -2, 58: 2, 70: -2, 77: -2, 82: 2},
)


def point_dictionary():
    a, b, c, d = membership.base.coords
    return membership.regular.dictionary(membership.six(
        [-1, b+d, c+1, -c, -b-d, -c]))


def plus_family():
    """Return (global vector84, F, x, y, k); all points of F=0 are Poisson.

    The origin is Xi_0; the rational smooth parameter surface is
    y=2*k/(k-1)-x*(k+2).  The certified sample is (x,y,k)=(1,0,-1).
    """
    a, b, c, d = membership.base.coords
    x, y, k = s.symbols('x y k')
    lam = (k*x+2*x+y)/2
    q, T, H = c-d, k*a-b+1, 2*c*(a-b)+d
    R = (k+2)*b*c-b*d
    six = [
        -1+lam*(a-b+1)-2*b*x-2*k*x*b*(a-b),
        b+d-lam*H-x*(R+c*q)+x*x*c*q*T,
        c+1+k*a-lam*H-x*(R+d*q)+x*x*d*q*T,
        c*(lam-1-x*((k+1)*b+q)+x*x*(k-1)*b*q),
        (k-1)*b-d+lam*c-x*((k+1)*b*c+d*q)+x*x*(k-1)*b*d*q,
        c*(x*q-1)*(x*q+1),
    ]
    pi = membership.regular.dictionary(membership.six(six))
    vector = s.Matrix(engine.coordinates(normalize(pi)))
    F = x*k*k+(x+y-2)*k-2*x-y
    return vector, F, x, y, k


def involution(pi):
    """Minus pushforward by (a,b,c,d)->(a,-b,c,-d); fixes Xi_0."""
    eps = (1, -1, 1, -1)
    return {ij: {mon: -eps[ij[0]]*eps[ij[1]]*(-1)**(mon[1]+mon[3])*co
                 for mon, co in poly.items()} for ij, poly in pi.items()}


def setup():
    point = point_dictionary()
    jac = s.Matrix(engine.derivative_matrix(point))
    orbit = s.Matrix(engine.parameter_matrix(point, [point]))
    delta = s.zeros(84, 6)
    for j, entries in enumerate(TWICE_ENTRIES):
        for i, value in entries.items():
            delta[i, j] = s.Rational(value, 2)
    assert rank(jac) == 63 and rank(orbit) == 15
    assert jac*delta == s.zeros(160, 6)
    assert rank(orbit.row_join(delta)) == 21
    rows, cols = list(jac.T.rref()[1]), list(jac.rref()[1])
    inverse = jac.extract(rows, cols).inv()
    image = jac[:, cols]
    z = s.symbols('z0:6')
    d1 = delta*s.Matrix(z)
    q2 = jacobi_vector(bivector(d1))
    d2 = s.zeros(84, 1)
    for i, q in zip(cols, -inverse*q2[rows, :]):
        d2[i] = s.expand(q)
    f2 = (q2+jac*d2).applyfunc(s.expand)
    return point, jac, orbit, delta, rows, cols, inverse, image, z, d1, d2, f2


def coefficient_matrix(expressions, variables, degree):
    monomials = [s.prod(m) for m in combinations_with_replacement(variables, degree)]
    return s.Matrix([[s.Poly(q, *variables).coeff_monomial(m) for m in monomials]
                     for q in expressions])


def cancellation(matrix):
    """A constant projection cancelling its entire column space."""
    rows = list(matrix.T.rref()[1])
    cols = list(matrix.rref()[1])
    return rows, matrix[:, cols]*matrix.extract(rows, cols).inv()


def run(degree=4):
    (point, jac, orbit, delta, rows, cols, inverse, image,
     z, d1, d2, f2) = setup()
    a, b, c, d, e, f = z
    expected2 = [a*a-2*a*b-3*a*e+2*c*d-d*d,
                 a*c-b*d+17*e*f, a*f, (2*b+e)*f,
                 c*f, e*(d-12*f), d*f, f*f]
    assert list(s.groebner(list(f2), *z, domain=s.QQ)) == list(s.groebner(expected2, *z, domain=s.QQ))
    mat2 = coefficient_matrix(f2, z, 2)
    assert rank(mat2) == 8
    r2, P2 = cancellation(mat2)
    q3 = s.Matrix(engine.coordinates(normalize(engine.jacobi_derivative(
        bivector(d1), bivector(d2))), engine.TARGET, engine.TKEYS))
    d3 = s.zeros(84, 1)
    for i, q in zip(cols, -inverse*q3[rows, :]):
        d3[i] = s.expand(q)
    f3 = (q3+jac*d3).applyfunc(s.expand)
    g3 = (f3-P2*f3[r2, :]).applyfunc(s.expand)
    expected3 = [a*b*b-b*c*d, a*b*d-c*d*d, b*b*d-c*c*d,
                 a*b*e, a*e*e, b*e*e-e**3/2,
                 a*a-2*a*b-3*a*e+2*c*d-d*d, a*c-b*d, d*e, f]
    gb3 = s.groebner([*f2, *g3, f], *z, order='grevlex')
    assert list(gb3) == expected3
    print('Xi_0: full J63, orbit+scale15, quotient6; eight quadratic equations PASS', flush=True)
    print('Genuine cubic initial equations: support contained in four 2-planes; local dimension <=17 PASS', flush=True)

    planes = [
        {a: 0, d: 0, e: 0, f: 0},
        {a: 0, d: 0, e: 2*b, f: 0},
        {a: d, b: c, e: 0, f: 0},
        {a: -d, b: -c, e: 0, f: 0},
    ]
    for sub in planes:
        zero(q.subs(sub, simultaneous=True) for q in gb3)

    if degree == 4:
        q4 = (jacobi_vector(bivector(d2))+s.Matrix(engine.coordinates(
            normalize(engine.jacobi_derivative(bivector(d1), bivector(d3))),
            engine.TARGET, engine.TKEYS))).applyfunc(s.expand)
        f4 = (q4-image*inverse*q4[rows, :]).applyfunc(s.expand)
        g4 = (f4-P2*f4[r2, :]).applyfunc(s.expand)
        # These are actual equations: constant combinations of F, and z_i F_j.
        # Their quadratic terms vanish identically.  Cancel their cubic terms.
        h3 = s.Matrix([*g3, *(t*f2[i] for t in z for i in r2)])
        h4 = s.Matrix([*g4, *(t*f3[i] for t in z for i in r2)])
        mat3 = coefficient_matrix(h3, z, 3)
        r3, P3 = cancellation(mat3)
        initial4 = (h4-P3*h4[r3, :]).applyfunc(s.expand)
        expected4 = [b**3*e-e**4/8, b*b*c*e, b*c*c*e+c*c*e*e/2,
                     c**3*e, c*e**3, *expected3]
        gb4 = s.groebner([*gb3, *initial4], *z, order='grevlex')
        assert list(gb4) == expected4
        assert rank(mat3) == 41
        assert rank(coefficient_matrix(initial4, z, 4)) == 87
        for sub in (planes[0], planes[2], planes[3],
                    {a: 0, c: 0, d: 0, e: 2*b, f: 0}):
            zero(q.subs(sub, simultaneous=True) for q in gb4)
        print('Genuine quartic initial equations: support contained in three 2-planes and one line PASS', flush=True)

    vector, F, x, y, k = plus_family()
    assert vector.subs({x: 0, y: 0, k: 0}) == s.Matrix(engine.coordinates(point))
    curve = s.groebner([F], k, y, x, domain=s.QQ)
    assert all(curve.reduce(s.expand(q))[1] == 0 for q in jacobi_vector(bivector(vector)))
    assert s.expand(F-(k-1)*(y+x*(k+2))+2*k) == 0
    assert s.diff(F, k).subs({x: 0, y: 0, k: 0}) == -2
    slice_z = s.Matrix((y, x, x, y, 0, -2*x*x))
    normal = vector-s.Matrix(engine.coordinates(point))-delta*slice_z
    zero(normal[i] for i in range(84) if i not in cols)
    zero(vector.diff(x).subs({x: 0, y: 0, k: 0})
         -vector.diff(k).subs({x: 0, y: 0, k: 0})-delta[:, 1]-delta[:, 2])
    zero(vector.diff(y).subs({x: 0, y: 0, k: 0})
         -vector.diff(k).subs({x: 0, y: 0, k: 0})/2-delta[:, 0]-delta[:, 3])
    assert rank(orbit.row_join(delta[:, 1]+delta[:, 2]).row_join(delta[:, 0]+delta[:, 3])) == 17
    sample = vector.subs({x: 1, y: 0, k: -1})
    sample_pi = normalize(bivector(sample))
    assert not normalize(engine.jacobi(sample_pi))
    assert rank(engine.derivative_matrix(sample_pi)) == 67
    assert rank(engine.parameter_matrix(sample_pi, [sample_pi])) == 15
    assert rank(s.Matrix(8, 8, list(sample[10:74]))) == 5
    assert normalize(involution(point)) == normalize(point)
    for j, sign in enumerate((1, 1, -1, -1, 1, -1)):
        assert normalize(involution(bivector(delta[:, j]))) == normalize(bivector(sign*delta[:, j]))
    minus_vector = s.Matrix(engine.coordinates(normalize(involution(bivector(vector)))))
    minus_z = s.Matrix((y, x, -x, -y, 0, 2*x*x))
    minus_normal = minus_vector-s.Matrix(engine.coordinates(point))-delta*minus_z
    zero(minus_normal[i] for i in range(84) if i not in cols)
    print('Irreducible rational surface of actual global Poisson structures; Xi_0 and sample lie on it PASS', flush=True)
    print('Two smooth formal 17-dimensional branches, tangent P+/P-, and local dimension exactly17 PASS', flush=True)
    print('Sample: J67, orbit+scale15, mixed5. Membership identity is checked in image_final.', flush=True)
    print('PASS: no exhaustion of formal branches or full local-ring determination asserted.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--degree', choices=(3, 4), type=int, default=4)
    run(parser.parse_args().degree)
