"""The second half-resonant orbit lies in the known concurrent component.

2026-12-08 / v0.52. Python 3 + SymPy. Universal global Poisson identities,
legal product-projective maps, an actual affine Poisson pencil through the
second normal orbit, exact full tangent / actual-family ranks, and genuine
degree-four initial equations of the full transverse germ.
No new component or full completed local ring is inferred from these ranks.
"""
import argparse
from itertools import combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_minimal_constant as minimal
import check_product_doubleline_highest_exceptional as concurrent
from check_product_doubleline_highest_proportional import move
from check_product_triangle_zero_pure_components import integer_columns

g, base, regular, engine = minimal.g, minimal.base, minimal.regular, minimal.engine
a, b, c, d = base.coords
PARAMETERS = s.symbols('alpha beta gamma delta epsilon zeta h0 h1 h2 h3')
THETA_VALUES = (0, 1, 0, -1, 1, 0, 0, 0, 0, 2)
PHI = (a, 2*b, 1/d, c/d)
PHI_INVERSE = (a, b/2, d/c, 1/c)


def quadratic_family(alpha, beta, gamma, delta, epsilon, zeta, h0, h1, h2, h3):
    A = alpha*a*a+2*beta*a+gamma
    B = alpha*c*c+2*delta*c+epsilon
    C = alpha*a*c+delta*a+beta*c+zeta
    R = -(alpha*c+delta)*b+(alpha*a+beta)*d+h0+h1*a+h2*c+h3*a*c
    return g.six([A, 0, C, -C, R, B])


def theta():
    return minimal.half_families(0, 1, 1, 1, 0)[1]


def universal_family():
    pi = quadratic_family(*PARAMETERS)
    # Independently expand all four coordinate Jacobi expressions.
    for i, j, k in combinations(range(4), 3):
        value = sum(pi[i, l]*s.diff(pi[j, k], base.coords[l])
                    + pi[j, l]*s.diff(pi[k, i], base.coords[l])
                    + pi[k, l]*s.diff(pi[i, j], base.coords[l]) for l in range(4))
        assert s.expand(value) == 0
    base.zero(base.jacobi(pi))
    g.globality(pi, PARAMETERS)
    u, v, k = s.symbols('u v k')
    base.zero(quadratic_family(1, 0, u, 0, v, 1, k, 0, 0, 0)
              - concurrent.symmetric(u, v, k))
    # Both maps are explicitly product PGL transformations.
    source = s.diag(1, 1, 2)
    target = s.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    assert source.det() == 2 and target.det() == 1
    rule = dict(zip(base.coords, PHI_INVERSE))
    base.zero(s.Matrix(PHI).subs(rule, simultaneous=True)-s.Matrix(base.coords))
    transformed = move(theta(), PHI, PHI_INVERSE)
    base.zero(transformed-quadratic_family(*THETA_VALUES))
    print('Ten-parameter affine family: universal Jacobi/globality, full symmetric '
          'R_cc embedding, and exact product-PGL theta identity: PASS', flush=True)
    return pi


def membership_pencil():
    h = s.symbols('h')
    pi = g.six([
        a+h*a*a/2,
        1-a*d+h*a,
        0,
        c+b*d+a*(1-c*d/2)+h*(a*c-b),
        d*(1-a*d+h*a)/2,
        d*d*(d-2)+h*d])
    base.zero(pi.subs(h, 0)-theta())
    base.zero(base.jacobi(pi))
    g.globality(pi, (h,))
    normal = quadratic_family(h, 1, 0, -1, 1, 0, 0, 0, 0, 2)
    base.zero(move(pi, PHI, PHI_INVERSE)-normal)
    # For every h!=0 this legal affine product map gives an existing
    # symmetric representative. The value h=0 follows by closedness.
    forward = (h*a+1, b-a/h+1/h**2, h*c-1, d+2/h**2)
    inverse = ((a-1)/h, b+(a-2)/h**2, (c+1)/h, d-2/h**2)
    source = s.Matrix([[1, 0, 0], [1, h, 0], [1/h**2, -1/h, 1]])
    target = s.Matrix([[1, 0, 0], [-1, h, 0], [2/h**2, 0, 1]])
    assert source.det() == target.det() == h
    base.zero((s.Matrix(forward).subs(dict(zip(base.coords, inverse)), simultaneous=True)
               - s.Matrix(base.coords)).applyfunc(s.cancel))
    base.zero((move(normal, forward, inverse)
               - concurrent.symmetric(-1, h-1, -3/h**2)).applyfunc(s.cancel))
    print('Actual affine Poisson pencil through theta; for every h!=0, exact '
          'normalization to Sigma(-1,h-1,-3/h^2), with no extra scale: PASS', flush=True)
    return pi, h


def exact_rank_certificate(name, matrix, expected, show=False):
    matrix = s.Matrix(matrix)
    assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == expected
    data = integer_columns(matrix)
    certificate = engine.rank_certificate(data)
    assert certificate[0] == expected
    assert engine.det_mod([[data[i][j] for j in certificate[2]]
                           for i in certificate[1]]) == certificate[3]
    print(f'{name}: exact QQ rank {expected}, minor mod101 {certificate[3]}: PASS', flush=True)
    if show:
        print('  rows', certificate[1], flush=True)
        print('  columns', certificate[2], flush=True)
    return certificate[3]


def certificates(pi, pencil, h, show=False):
    rule = dict(zip(PARAMETERS, THETA_VALUES))
    point = regular.dictionary(pi.subs(rule))
    directions = [regular.dictionary(pi.diff(t).subs(rule)) for t in PARAMETERS]
    J = s.Matrix(engine.derivative_matrix(point))
    G = s.Matrix(engine.parameter_matrix(point, []))
    GS = s.Matrix(engine.parameter_matrix(point, [point]))
    D = s.Matrix(engine.parameter_matrix(point, [point]+directions))
    Dalpha = s.Matrix(engine.parameter_matrix(point, [point, directions[0]]))
    base.zero(J*D)
    minors = [exact_rank_certificate('Phi(theta)/'+name, matrix, expected, show)
              for name, matrix, expected in zip(
                  ('J', 'G', 'G+scale', 'D_ten', 'D_alpha'),
                  (J, G, GS, D, Dalpha), (65, 15, 16, 17, 17))]
    assert minors == [1, 41, 40, 72, 28]
    mixed = s.Matrix(8, 8, engine.coordinates(point)[10:74])
    assert DomainMatrix.from_Matrix(mixed).convert_to(s.QQ).rank() == 4
    # A separate smooth point on the actual pencil confirms its nonconstant
    # transverse motion. This is not used as a substitute for the exact
    # all-h normalization above.
    smooth = regular.dictionary(pencil.subs(h, 2))
    tangent = regular.dictionary(pencil.diff(h).subs(h, 2))
    Js = s.Matrix(engine.derivative_matrix(smooth))
    Ds = s.Matrix(engine.parameter_matrix(smooth, [smooth, tangent]))
    base.zero(Js*Ds)
    exact_rank_certificate('pencil h=2/J', Js, 67, show)
    exact_rank_certificate('pencil h=2/D', Ds, 17, show)
    print('All four-parameter second-family limits belong by the previously '
          'proved single-orbit closure; no new component is counted.', flush=True)



def local_transverse_bound(show=False):
    """True degree-2/3/4 initial equations of the full transverse germ.

    The image variables are eliminated by the formal implicit function
    theorem.  Constant cancellations, and then linear multiples of the
    quadratic pivot equations, produce genuine initial equations; this is
    not the Jacobi ideal of a naively truncated three-jet.
    """
    from check_product_triangle_zero_lifting import bivector, jacobi_vector, normalize
    from check_product_doubleline_image_local import coefficient_matrix, cancellation
    point = regular.dictionary(g.six([
        a, 1-a*d, 0, c+b*d+a*(1-c*d/2), d*(1-a*d)/2, d*d*(d-2)]))
    J = s.Matrix(engine.derivative_matrix(point))
    orbit = s.Matrix(engine.parameter_matrix(point, [point]))
    directions = [
        [8*a*a/7, (-9*a*d+18*a+1)/7, 0,
         a*c+(5*b*d-10*b)/7, s.Rational(1, 7), 0],
        [-2*a*a, 3*a*d-6*a+1, 0, -b*d+2*b, a*d, 0],
        [-a**3/2+15*a*a/8-4*a*b+b,
         -3*a*a+3*a*c*d/2-3*a*c-3*a*d/8+9*a/2+c-s.Rational(9, 8),
         3*a*d*d/2-3*a*d+d/2-1,
         -3*a*b-a*c*c/2+3*b*c*d/2-3*b*c-3*b*d/8+3*b/2+c*c,
         -a*c*d/2+a/2+3*b*d*d/2-3*b*d+c*d-c/2-s.Rational(1, 4), 1]]
    delta = s.Matrix.hstack(*[
        s.Matrix(engine.coordinates(regular.dictionary(g.six(v))))
        for v in directions])
    qqrank = lambda M: DomainMatrix.from_Matrix(M).convert_to(s.QQ).rank()
    assert (qqrank(J), qqrank(orbit), qqrank(orbit.row_join(delta))) == (65, 16, 19)
    base.zero(J*delta)
    base.zero(J*orbit)
    rows, cols = list(J.T.rref()[1]), list(J.rref()[1])
    inverse = J.extract(rows, cols).inv()
    image = J[:, cols]
    variables = s.symbols('s t u')
    x, y, z = variables
    first = delta*s.Matrix(variables)

    def correction(q):
        result = s.zeros(84, 1)
        for i, value in zip(cols, -inverse*q[rows, :]):
            result[i] = s.expand(value)
        return result

    def bracket(v, w):
        return s.Matrix(engine.coordinates(normalize(engine.jacobi_derivative(
            bivector(v), bivector(w))), engine.TARGET, engine.TKEYS))

    quadratic = jacobi_vector(bivector(first))
    second = correction(quadratic)
    f2 = (quadratic+J*second).applyfunc(s.expand)
    assert list(s.groebner(list(f2), *variables)) == [x*z-s.Rational(7, 2)*y*z, z*z]
    r2, P2 = cancellation(coefficient_matrix(f2, variables, 2))
    base.zero(f2-P2*f2[r2, :])
    cubic = bracket(first, second)
    third = correction(cubic)
    f3 = (cubic+J*third).applyfunc(s.expand)
    g3 = (f3-P2*f3[r2, :]).applyfunc(s.expand)
    base.zero(g3.subs(z, 0))
    quartic = (jacobi_vector(bivector(second))+bracket(first, third)).applyfunc(s.expand)
    f4 = (quartic-image*inverse*quartic[rows, :]).applyfunc(s.expand)
    g4 = (f4-P2*f4[r2, :]).applyfunc(s.expand)
    h3 = s.Matrix([*g3, *(v*f2[i] for v in variables for i in r2)])
    h4 = s.Matrix([*g4, *(v*f3[i] for v in variables for i in r2)])
    r3, P3 = cancellation(coefficient_matrix(h3, variables, 3))
    base.zero(h3-P3*h3[r3, :])
    initial4 = (h4-P3*h4[r3, :]).applyfunc(s.expand)
    q1 = (2*x-7*y)*(22*x+7*y)*(30*x-77*y)*(706*x-581*y)
    q2 = (2*x-7*y)*(29432760*x**3-96046308*x*x*y
                    +39697042*x*y*y+11812185*y**3)
    for i, q in ((80, q1), (161, q2)):
        ratio = s.cancel(initial4[i].subs(z, 0)/q)
        assert ratio.is_Rational and ratio != 0
        if show:
            print('quartic initial index / rational multiplier', i, ratio)
    assert s.Poly(s.gcd(q1, q2), x, y).monic().as_expr() == x-s.Rational(7, 2)*y
    base.zero(initial4.subs({x: s.Rational(7, 2)*y, z: 0}))
    # A genuine family in R_cc, checked separately, gives the lower bound 17.
    # No claim that the three-variable ideal is radical or has one formal branch.
    print('Full theta germ: tangent19/orbit16, quadratic ideal '
          '<u(s-7t/2),u^2>, genuine quartic initials with radical '
          '<u,2s-7t>, local dimension upper bound17: PASS', flush=True)
    if show:
        print('Jacobi pivot rows', rows)
        print('Jacobi pivot columns', cols)
        print('quadratic residual pivot indices', r2)
        print('cubic cancellation pivot indices', r3)


def main(show=False):
    pi = universal_family()
    pencil, h = membership_pencil()
    certificates(pi, pencil, h, show)
    local_transverse_bound(show)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
