"""All closed-point membership for the resonant zero-center boundary input.

2026-12-10 / v0.67. Python 3 + SymPy; exact rational arithmetic.
The two-equation parameter space is covered by the irreducible closure of
k != 0 and two affine six-spaces. The latter have a universal double-line
pencil. A smooth point of the main closure lies in the existing C_x^tr
component by an actual product-projective change of coordinates.
The irreducibility/closedness argument is in the manuscript; no equality
of scheme ideals, new global component, or formal proof is asserted.
"""
import argparse

import sympy as s

import check_product_concurrent_zero_center as previous
import check_product_doubleline_log_nonzero as known

base, regular = previous.base, previous.regular
engine = regular.engine
a, b, c, d = base.coords
E = base.E
matrix, push, zero = previous.matrix, previous.push, previous.zero
lam, h, q, r, theta, k, v, w = s.symbols('lam h q r theta k v w')
PARAMETERS = (lam, h, q, r, theta, k, v, w)


def original_family():
    P = E(0, 1)
    u = q*k-h*(theta+1)
    phi = -lam*(theta+1)+r*k+2*theta+1
    Q = s.Matrix([[-(lam+1)/3, -q, -r], [0, (2-lam)/3, 0],
                  [0, h, (2*lam-1)/3]])
    S = s.Matrix([[-(theta+phi)/3, -v, -w], [0, (2*theta-phi)/3, 0],
                  [k, u, (-theta+2*phi)/3]])
    D = -(theta+1)*P+k*E(2, 1)
    pi = base.bivector((1-a)*P, Q+a*S+b*D, 0)
    pi[0, 1], pi[1, 0] = a*(a-1), -a*(a-1)
    return pi


def affine_family():
    """The same input after (c,d) -> (1/c,d/c)."""
    F = h+(lam-1)*d
    return matrix([
        a*(a-1), 1-a, 0,
        -(1+a*theta)*c-(theta+1)*b-(r+a*w)*d-q-a*v,
        k*(a*c+b)+F*(1-a*(theta+1))+a*k*(r*d+q), 0])


def input_and_boundary_exchange():
    original, affine = original_family(), affine_family()
    zero(push(original, [a, b, 1/c, d/c], {c: 1/c, d: d/c})-affine)
    previous.globality(original)
    previous.globality(affine)
    f = k*(v-theta*q)+theta*(theta+1)*h
    g = k*(w-theta*r)+theta*(theta+1)*(lam-1)
    zero(s.Matrix(base.jacobi(affine))-s.Matrix([0, 0, 0, -a*(f+d*g)]))
    # An actual source projectivity, with its inverse equal to itself.
    forward = [a/(a-1), b/(a-1), c, d]
    inverse = {a: a/(a-1), b: b/(a-1)}
    zero(s.Matrix(forward).subs(inverse, simultaneous=True)-s.Matrix(base.coords))
    change = {theta: -theta-1, k: -k, v: -q-v, w: -r-w}
    zero(-push(original, forward, inverse)-original.subs(change, simultaneous=True))
    print('Full resonant input, target chart, and actual three-boundary exchange: PASS')


def irreducible_cover_inputs():
    """Verify the rational main chart and limits needed for the closed cover."""
    affine = affine_family()
    T = theta*(theta+1)
    main_rule = {v: theta*q-T*h/k, w: theta*r-T*(lam-1)/k}
    zero(base.jacobi(affine.subs(main_rule, simultaneous=True)))
    x, y, eps = s.symbols('x y eps')
    # At k=0, theta not in {0,-1}, the equations force h=lam-1=0.
    # These points are limits of k!=0 while x,y,q,r,theta are retained.
    arc = {k: eps, h: -eps*x/T, lam: 1-eps*y/T,
           v: theta*q+x, w: theta*r+y}
    f = k*(v-theta*q)+T*h
    g = k*(w-theta*r)+T*(lam-1)
    zero([f.subs(arc, simultaneous=True), g.subs(arc, simultaneous=True)])
    zero(affine.subs(arc, simultaneous=True).subs(eps, 0)
         -affine.subs({k: 0, h: 0, lam: 1,
                       v: theta*q+x, w: theta*r+y}, simultaneous=True))
    for value in (0, -1):
        zero(base.jacobi(affine.subs({k: 0, theta: value}, simultaneous=True)))
    print('Main rational six-parameter chart, all required limits, two exceptional A6 inputs: PASS')


def exceptional_pencil():
    pi = affine_family().subs({theta: 0, k: 0}, simultaneous=True)
    F = h+(lam-1)*d
    eta = matrix([0, 0, 0, 0, -F, F])
    parameter = s.symbols('parameter')
    family = pi+parameter*eta
    previous.globality(family)
    zero(base.jacobi(family))
    zero([family[2, 3]-parameter*(h+(lam-1)*d)])
    # lambda != 1 and parameter != 0 give a double line plus a distinct line.
    # Density includes lambda=1, F=0, and every other parameter value.
    print('Universal exceptional-branch pencil with B=t(h+(lambda-1)d): PASS')


def normalized_principal_family(ell, emm, z):
    return matrix([a*(a-1), 1-a, 0,
                   -b-c-(ell+emm)*d+z*(emm*a+ell-1),
                   a*c+b+(a*emm+ell)*d, z])


def principal_point_and_component(show=False):
    ell, emm, z = s.symbols('ell emm z')
    family = normalized_principal_family(ell, emm, z)
    previous.globality(family)
    zero(base.jacobi(family))
    # This is the existing C_x^tr family on ell*(emm-1) != 0.
    substituted = known.family().subs({
        known.mu: ell+emm-1, known.beta: z*ell/(emm-1),
        known.t: emm-1, known.e: 1/(emm-1)}, simultaneous=True)
    new_d = ((emm-1)*c-d)/ell
    forward = [a+1, b, -d-(ell+emm)*new_d-z, new_d]
    inverse = {a: a-1, c: (-c-emm*d-z)/(emm-1), d: -c-(ell+emm)*d-z}
    zero(s.Matrix(forward).subs(inverse, simultaneous=True)-s.Matrix(base.coords))
    target = s.Matrix([[1, 0, 0], [-z, -(ell+emm)*(emm-1)/ell, emm/ell],
                       [0, (emm-1)/ell, -1/ell]])
    zero([target.det()-(emm-1)/ell])
    zero(push(substituted, forward, inverse)-family)
    point_rule = {ell: 2, emm: 3, z: 0}
    point = family.subs(point_rule)
    zero(point-affine_family().subs(
        {lam: 3, h: 0, q: 0, r: 5, theta: 0, k: 1, v: 0, w: 0},
        simultaneous=True))
    obj = regular.dictionary(point)
    J = engine.derivative_matrix(obj)
    parameter_directions = [regular.dictionary(family.diff(x).subs(point_rule))
                            for x in (ell, emm, z)]
    D = engine.parameter_matrix(obj, [obj]+parameter_directions)
    assert engine.annihilates(J, D)
    for name, entries, expected_rank, expected_minor in [('J', J, 67, 34), ('D', D, 17, 3)]:
        assert known.exact_rank(entries) == expected_rank
        certificate = engine.rank_certificate(entries)
        assert certificate[0] == expected_rank and certificate[3] == expected_minor
        if show:
            print(name, 'certificate (rank, rows, columns, determinant mod 101):', certificate)
    print('Actual all-parameter C_x^tr identification and smooth main point J67/D17, minors34/3: PASS')


def main(show=False):
    input_and_boundary_exchange()
    irreducible_cover_inputs()
    exceptional_pencil()
    principal_point_and_component(show)
    print('All resonant closed inputs: three-piece cover and membership certificates PASS')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true', help='print exact minor row/column indices')
    main(parser.parse_args().certificates)
