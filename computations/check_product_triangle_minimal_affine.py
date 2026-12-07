"""Minimal constant triangle boundary: two components and exact diagonal reduction.

2026-12-08 / v0.41. All identities over QQ. Full Poisson tangent matrices,
actual family differentials, exchange identities and global 84 coordinates.
The full minimal-Q slice is not claimed exhausted by these two components.
"""
from argparse import ArgumentParser

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product_triangle_affine_boundaries as af

ob, tb = af.ob, af.tb
a, b, c, d = tb.coords
E = ob.E
Q = E(0, 1)
t, h, k, p, q, r, x, y = s.symbols('t h k p q r x y')
sigma = s.symbols('sigma')


def six(values):
    pi = s.zeros(4)
    for ij, value in zip(ob.engine.PAIRS, values):
        pi[ij] = value
        pi[ij[::-1]] = -value
    return pi


def family(t, sigma, r):
    return six([a*b, a*c, t*a*d+r*c-sigma*r*b,
                sigma*b*c-c*c, b*d-c*d, (1-sigma)*c*d])


def resonant(r, y):
    return six([a*b, a*c-y*b*c*d, 3*a*d-y*b*d*d+r*c,
                -2*b*c-c*c, -b*d-c*d, c*d])


def rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def certificate(label, matrix, expected, show):
    matrix = s.Matrix(matrix)
    cert = ob.engine.rank_certificate(matrix.tolist())
    assert rank(matrix) == cert[0] == expected
    print(label, 'QQ rank', expected, 'minor', cert[3], 'mod101 PASS', flush=True)
    if show:
        print(' rows:', cert[1], '\n columns:', cert[2], flush=True)


def components(show):
    for name, pi, parameters, rule, jrank, drank in [
        ('B triangle', family(t, sigma, r), (t, sigma, r),
         {t: 4, sigma: 2, r: 1}, 67, 17),
        ('D triangle', resonant(r, y), (r, y),
         {r: 1, y: 1}, 68, 16),
    ]:
        tb.zero(ob.base.jacobi(pi))
        tb.minimal.global84(pi)
        point = ob.shared.engine_bivector(pi, rule)
        assert not ob.engine.jacobi(point)
        directions = [ob.shared.engine_bivector(pi.diff(v), rule)
                      for v in parameters]
        J = s.Matrix(ob.engine.derivative_matrix(point))
        D = s.Matrix(ob.engine.parameter_matrix(point, directions+[point]))
        assert J*D == s.zeros(J.rows, D.cols)
        certificate(name+' full Jacobi', J, jrank, show)
        certificate(name+' G+scale+family', D, drank, show)
        certificate(name+' mixed', s.Matrix(8, 8, ob.engine.coordinates(point)[10:74]), 5, show)
        G = ob.engine.parameter_matrix(point, [])
        GS = ob.engine.parameter_matrix(point, [point])
        print(name, 'G orbit / G+scale ranks', rank(G), rank(GS), flush=True)
    tb.zero([ob.pfaffian(family(t, sigma, r))
             -c*(sigma*b-c)*(a*d*(t-1)-r*(sigma*b-c))])
    assert ob.pfaffian(family(t, sigma, r)).subs(
        {t: 4, sigma: 2, r: 1, a: 1, b: 1, c: 1, d: 1}) == 2
    assert ob.pfaffian(resonant(1, 1)).subs({a: 1, b: 1, c: 1, d: 1}) == -8
    # Both families occur in the original S=0, Q=E01 slice.
    A = -tb.minimal.diagonal(t)
    H = s.diag(-(sigma+1)/3, (2*sigma-1)/3, (2-sigma)/3)
    tb.zero(family(t, sigma, r)-af.affine(
        A, H, r*E(2, 1), Q, -sigma*r*E(2, 0), (1-sigma)*c*d))
    tb.zero(resonant(r, y)-af.affine(
        -tb.minimal.diagonal(s.Integer(3)), s.diag(1, -1, 0),
        r*E(2, 1), Q, y*E(0, 2), c*d))
    print('Global Poisson families, Pfaffians, minimal constant Q descriptions PASS', flush=True)


def exchange():
    pi = family(t, sigma, r)
    swapped = tb.push(pi, [c, d, a, b], [c, d, a, b])
    # Source homogeneous permutation (1,2,0), target permutation (2,0,1).
    moved = tb.push(swapped, [b/a, 1/a, 1/d, c/d],
                    [1/b, a/b, d/c, 1/c])/(1-sigma)
    moved = tb.push(moved, [a, (sigma-1)*b, c, d],
                    [a, b/(sigma-1), c, d])
    tb.zero(moved-family((sigma+t-2)/(sigma-1),
                         sigma/(sigma-1), r/(sigma-1)))
    # A single smooth point fixed up to group and scale proves equality of
    # the exchanged irreducible components for the resonant orbit closure.
    pi = resonant(s.Integer(1), y)
    swapped = tb.push(pi, [c, d, a, b], [c, d, a, b])
    moved = -tb.push(swapped, [1/a, b/a, 1/c, d/c],
                     [1/a, b/a, 1/c, d/c])
    tb.zero(moved-pi)
    # The common-image doubleline bridge has this triangle normalization.
    h0, k0 = s.symbols('bridge_h bridge_k')
    bridge = six([a*b, (h0+1)*a*c/2+(b-d)/4, a*d,
                  b*c-k0*c*d, k0*b*d-k0*d*d, (k0-1)*c*d])
    tb.zero(tb.push(bridge, [a, b/k0, d, c], [a, k0*b, d, c])
            -family((h0+1)/2, k0, -s.Rational(1, 4)))
    # Independent identification of the third local branch at omega_0.
    local_point = six([a*b,
        (7*a*b*d-12*a*c-21*b*c*d+3*c*c)/4,
        -3*d*(5*a+7*b*d-c)/4, b*(7*b*d-4*c)/4,
        -3*b*d/4, -3*c*d/4])
    moved = -tb.push(local_point, [a/b, 1/b, d/c, 1/c],
                     [a/b, 1/b, 1/d, c/d])
    moved = tb.push(moved, [a, 4*b/7, c, d], [a, 7*b/4, c, d])
    tb.zero(moved-family(-s.Integer(2), s.Rational(1, 4),
                         -s.Rational(21, 4)))
    print('Exact exchange invariance; common-image and omega_0 third-branch identities PASS', flush=True)


def diagonal_coefficient_ideal():
    f,g,j=s.symbols('f g j')
    A=-tb.minimal.diagonal(t);H=s.diag(h,k,-h-k)
    P=p*Q+q*E(0,2)+r*E(2,1)
    R=x*Q+y*E(0,2)+q*(1-2*h-k)*E(1,2)-r*(1+h+2*k)*E(2,0)
    B=-(h+2*k)*c*d+f*d**3+g*c*d*d+j*c**3
    actual=list(tb.comm(H,P)+tb.comm(Q,R)-P)+list(tb.comm(H,R)-R)
    actual+=ob.coefficients([ob.lie(A,B),ob.lie(H,B),ob.lie(P,B)-ob.wedge(A,P)+ob.wedge(Q,R),ob.lie(Q,B)-ob.wedge(H,Q),ob.lie(R,B)-ob.wedge(A-H,R)])
    expected=[p*(h-k-1),x*(h-k-1),y*(2*h+k-1),q*(h+2*k-1)*(2*h+k-1),r*(h+2*k+1)*(2*h+k+1),j*(t-2),g*t,f*(2*t-1),k*j,g*(2*h+k),f*(h+k),p*(2*h+k+t-2)-2*g*r,q*(3*h+3*k+t-2)-3*f*r,3*q*j*(2*h+k-1)+x*(2*h+4*k+t-1),y*(2*h+4*k+t-1),g*r*(h+2*k+1),q*g*(2*h+k-1),q*(h-k+t)*(2*h+k-1)+3*f*r*(h+2*k+1)]
    tb.same_ideal(actual,expected,(t,h,k,p,q,r,x,y,f,g,j))
    print('Reduced diagonal minimal-Q: 18 exact equations PASS', flush=True)
    # Full 4 P + 8 R + 10 B input, with H diagonal and all t retained.
    u=s.symbols('u');rv=s.symbols('rv0:8');BB=tb.minimal.Bfull
    PP=u*s.diag(1,1,-2)+P
    RR=sum((z*M for z,M in zip(rv,ob.base.target)),s.zeros(3))
    full=list(tb.comm(H,PP)+tb.comm(Q,RR)-PP)+list(tb.comm(H,RR)-RR)
    full+=ob.coefficients([ob.lie(A,BB),ob.lie(H,BB),ob.lie(PP,BB)-ob.wedge(A,PP)+ob.wedge(Q,RR),ob.lie(Q,BB)-ob.wedge(H,Q),ob.lie(RR,BB)-ob.wedge(A-H,RR)])
    reduced=[u]+list(RR-R)+ob.coefficients([BB-B])+expected
    # Adjoin defining variables x,y,f,g,j to full equations; no denominator involved.
    full += [x+rv[6],y+rv[7],f-tb.minimal.q[6],g-tb.minimal.q[7],j-tb.minimal.q[9]]
    variables=(*rv,*tb.minimal.q,u,t,h,k,p,q,r,x,y,f,g,j)
    tb.same_ideal(full,reduced,variables)
    print('Full diagonal minimal-Q 4 P + 8 R + 10 B coefficient ideal, zero branches retained PASS', flush=True)

def main(show=False):
    components(show)
    exchange()
    diagonal_coefficient_ideal()


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
