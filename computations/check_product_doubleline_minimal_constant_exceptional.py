"""The complete constant minimal Jordan boundary and its open-orbit pair.

2026-12-08 / v0.52. Python 3 + SymPy. Universal identities, globality,
full 84-direction Jacobi certificates, and actual group/scale directions.
No saved elimination input is required. Component separation is proved
by pure types and the closed Poisson-simple-line incidence in the paper.
The complete closed-point Jordan slice is assigned using exact coordinate
identities, a polynomial Poisson pencil, and previously complete boundary
classifications. No new full local-ring claim is made for special points.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_nonzero_boundary as nb
from check_product_triangle_zero_pure_components import integer_columns
from check_product_doubleline_minimal_constant import (
    reduce_constants, rational_multiple_present)
from check_product_doubleline_highest_proportional import move
import check_product_doubleline_resonance_constant as resonance
import check_product_doubleline_log_nonzero as triple

g, base, regular, engine = nb.g, nb.base, nb.regular, nb.engine
a, b, c, d = base.coords


def family(r, z, v, w):
    r, z, v, w = map(s.sympify, (r, z, v, w))
    return g.six([a, 1+r*a*d+r*z*a*a/3, 0,
                  c+d+a*(w+v*d)+r*z*a*b/3, d+z*a,
                  -r*d*d/3+z/2])


def swap(pi):
    return pi.subs({a: c, b: d, c: a, d: b}, simultaneous=True).extract(
        (2, 3, 0, 1), (2, 3, 0, 1))


def residual_family(p, r, F, v, w):
    p, r, F, v, w = map(s.sympify, (p, r, F, v, w))
    return g.six([a, 1+a*(p+r*d), 0,
                  c+d-b*p+a*(w+v*d), d, d*(F*d+p)])


def constant_pure_pencil(x, beta, epsilon):
    x, beta, epsilon = map(s.sympify, (x, beta, epsilon))
    return g.six([a*(1+x*epsilon*a), 1+x*epsilon*a, 0,
                  (1+x*epsilon*a)*(c+d)+(epsilon-1)*beta*a,
                  d-x*b+x*a*(c+d)+2*beta*a, beta])


def universal():
    r, z, v, w = parameters = s.symbols('r z v w')
    pi = family(*parameters)
    zero = s.zeros(3)
    data = (g.projective(p0=1), zero, g.projective(p2=r),
            g.projective(p1=1, p2=1, q2=1), zero,
            g.projective(p0=w, p2=v, q0=z),
            g.projective(p0=r*z/3), zero)
    U, V = nb.matrices(*data)
    B = -r*d*d/3+z/2
    base.zero(regular.pi_matrix(U, V, B)-pi)
    F, q = nb.conditions(*data, B)
    base.zero([value for matrix in F.values() for value in matrix])
    base.zero(q.values())
    base.zero(base.jacobi(pi))
    g.globality(pi, parameters)
    base.zero(list(g.field(U.subs(a, 0))-s.Matrix([1, 0])))
    base.zero(list(g.field(V.subs(a, 0))-s.Matrix([c+d, d])))
    pf = s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])
    shifted_d = d+z*a/2
    base.zero([pf+shifted_d*(1+4*r*a*shifted_d/3), pf.subs(a, 0)+d])
    source = [
        s.Matrix([1+r*z*a*a/3, w*a+r*z*a*b/3]),
        s.Matrix([r*a, v*a+1]), s.Matrix([0, 1]), s.Matrix([0, z*a])]
    target = [s.Matrix(x) for x in ((1, 0), (d, 0), (c, d), (0, 1))]
    mixed = sum((x*y.T for x, y in zip(source, target)), s.zeros(2))
    base.zero(mixed-pi[:2, 2:])
    source_minor = s.Matrix([
        [s.Poly(x[i], a, b).coeff_monomial(mon) for x in source]
        for i, mon in ((0, 1), (0, a), (1, 1), (1, a))])
    base.zero([source_minor.det()-r*z])
    target_minor = s.Matrix([
        [s.Poly(x[i], c, d).coeff_monomial(mon) for x in target]
        for i, mon in ((0, 1), (0, d), (0, c), (1, 1))])
    assert target_minor.det() == 1
    base.zero(base.jacobi(swap(pi)))
    g.globality(swap(pi), parameters)
    base.zero(swap(swap(pi))-pi)
    # The second homogeneous cubic is y0*(-r*y2^2/3+z*y0^2/2).
    base.zero([s.discriminant(B, d)-2*r*z/3])
    print('All parameters: 10+8 conditions, global Jacobi, boundary, Pfaffian, '
          'mixed <=4 and mixed=4 for rz!=0, pure factors and exchange: PASS', flush=True)
    return pi, parameters


def certificates(pi, parameters, show=False):
    point_rule = dict(zip(parameters, (3, 2, 1, 1)))
    for name, current, minors in [
            ('x', pi, (75, 99, 99, 67, 6)),
            ('y', swap(pi), (21, 15, 60, 81, 6))]:
        point = regular.dictionary(current.subs(point_rule))
        directions = [regular.dictionary(current.diff(t).subs(point_rule))
                      for t in parameters]
        J = s.Matrix(engine.derivative_matrix(point))
        G = s.Matrix(engine.parameter_matrix(point, []))
        GS = s.Matrix(engine.parameter_matrix(point, [point]))
        D = s.Matrix(engine.parameter_matrix(point, [point]+directions))
        mixed = s.Matrix(8, 8, engine.coordinates(point)[10:74])
        base.zero(J*D)
        for label, matrix, rank, minor in zip(
                ('J', 'G', 'G+scale', 'D', 'mixed'),
                (J, G, GS, D, mixed), (68, 15, 16, 16, 4), minors):
            assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank
            data = integer_columns(matrix)
            result = engine.rank_certificate(data)
            assert result[0] == rank and result[3] == minor
            assert engine.det_mod([[data[i][j] for j in result[2]]
                                   for i in result[1]]) == minor
            print(f'{name}/{label}: exact QQ rank {rank}, minor mod101 {minor}: PASS', flush=True)
            if show:
                print('  rows', result[1], flush=True)
                print('  columns', result[2], flush=True)


def adjacent_branch():
    """The r!=0 closed-point family and its exact two residual conditions."""
    p, r, F, v, w, z = s.symbols('p r F v w z')
    pi = g.six([a, 1+a*(p+r*d)+r*z*a*a/3, 0,
                c+d-b*p+a*(w+v*d)+r*z*a*b/3, d+z*a,
                F*d*d+p*d+z/2])
    wanted = [0, 0, 0, a*z*(6*F*d+2*r*d+9*p)/3]
    base.zero([x-y for x, y in zip(base.jacobi(pi), wanted)])
    base.zero(pi.subs({p: 0, F: -r/3}, simultaneous=True)-family(r, z, v, w))
    base.zero(base.jacobi(pi.subs(z, 0)))
    base.zero(pi.subs(z, 0)-residual_family(p, r, F, v, w))
    print('Adjacent six-parameter input: exact conditions pz=z(3F+r)=0; '
          'the component family includes all r=0 or z=0 limits: PASS', flush=True)


def residual_membership():
    p, r, F, v, w = parameters = s.symbols('p r F v w')
    pi = residual_family(*parameters)
    base.zero(base.jacobi(pi))
    g.globality(pi, parameters)
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    base.zero([pf-d*(-1+(F-r)*a*d)])
    phi, inverse = [c, d, b, a], [d, c, a, b]
    base.zero(s.Matrix(phi).subs(dict(zip(base.coords, inverse)), simultaneous=True)
              -s.Matrix(base.coords))
    base.zero(-move(resonance.family(), phi, inverse)
              -residual_family(1, 1, resonance.e, resonance.h, 0))
    print('All five-parameter J1: universal Jacobi/globality/Pfaffian; '
          '-Phi_*Lambda_(h,e)=J1_(1,1,e,h,0), Phi=(c,d,b,a): PASS', flush=True)


def constant_pure_membership():
    x, beta, epsilon, tau, u = s.symbols('x beta epsilon tau u')
    pi = constant_pure_pencil(x, beta, epsilon)
    base.zero(base.jacobi(pi))
    g.globality(pi, (x, beta, epsilon))
    before = triple.family().subs({triple.mu: 1/epsilon-1,
        triple.beta: beta/tau**2, triple.t: tau, triple.e: epsilon}, simultaneous=True)
    phi = [a+1/(tau*epsilon), b,
           tau*(1-1/epsilon)*c+tau*d+beta/tau, tau*c/epsilon-tau*d]
    inverse = [a-1/(tau*epsilon), b, (c+d-beta/tau)/tau,
               (c+d-beta/tau)/(tau*epsilon)-d/tau]
    base.zero(s.Matrix(phi).subs(dict(zip(base.coords, inverse)), simultaneous=True)
              -s.Matrix(base.coords))
    base.zero(-move(before, phi, inverse)-constant_pure_pencil(-tau, beta, epsilon))
    source = s.Matrix([[1, 0, 0], [1/(tau*epsilon), 1, 0], [0, 0, 1]])
    target = s.Matrix([[1, 0, 0], [beta/tau, tau*(1-1/epsilon), tau],
                       [0, tau/epsilon, -tau]])
    assert source.det() == 1
    base.zero([target.det()+tau*tau])
    original = g.six([a, 1, 0,
        c+d-u*b+a*(u*c+(u-u*u/x)*d+beta*(2*u/x-1)),
        d-x*b+a*(x*c+(x-u)*d+2*beta), beta])
    base.zero(move(original, [a, b, c-u*d/x, d], [a, b, c+u*d/x, d])
              -constant_pure_pencil(x, beta, 0))
    base.zero(base.jacobi(original))
    print('Constant-pure Jordan branch: exact u-removing shear; Xi pencil '
          'universal Jacobi/globality and exact C_x^tr identity, '
          'projective determinants 1,-tau^2: PASS', flush=True)


def jordan_closed_slice():
    """The complete ten-variable, eighteen-equation closed Jordan slice.

    The initial 58 coefficients are unrestricted. All eliminations preceding
    the three explicitly checked pure powers have constant rational pivots.
    No saved slice or generic-parameter division is used.
    """
    fixed = dict.fromkeys(base.xs[16:24]+base.xs[32:40], 0)
    fixed[base.xs[18]] = 1
    U, V = base.U.subs(fixed, simultaneous=True), base.V.subs(fixed, simultaneous=True)
    equations = base.coeffs(base.jacobi(regular.pi_matrix(U, V, base.B)), base.coords)
    assert len(equations) == 166
    U, V, B, free, equations = regular.row_reduce(U, V, base.B, equations)
    assert (len(free), len(equations)) == (37, 83)
    fixed_C = {base.xs[26]: 0, base.xs[27]: 0,
               base.xs[25]: 1, base.xs[28]: 1}
    result = reduce_constants(U.subs(fixed_C), V.subs(fixed_C), B.subs(fixed_C),
                              [s.expand(f.subs(fixed_C)) for f in equations])
    U, V, B, free, equations = result
    assert (len(free), len(equations)) == (13, 47)
    for index, power in ((9, 2), (12, 3), (47, 3)):
        assert rational_multiple_present(equations, base.xs[index]**power)
    closed = dict.fromkeys([base.xs[i] for i in (9, 12, 47)], 0)
    result = reduce_constants(U.subs(closed), V.subs(closed), B.subs(closed),
                              [s.expand(f.subs(closed)) for f in equations])
    U, V, B, free, equations = result
    assert (len(free), len(equations)) == (10, 18)
    F, p, t, r, u, y, w, z, v, x = s.symbols('F p t r u y w z v x')
    rule = {base.bs[2]: F, base.xs[2]: p, base.xs[3]: t, base.xs[4]: r,
            base.xs[40]: u, base.xs[41]: y, base.xs[42]: w, base.xs[43]: z,
            base.xs[44]: v, base.xs[45]: x}
    assert set(rule) == set(free)
    U, V, B = [s.expand(obj.subs(rule, simultaneous=True)) for obj in (U, V, B)]
    equations = [s.expand(f.subs(rule, simultaneous=True)) for f in equations]
    D = g.projective(p0=p, p2=r, q0=t)
    C = g.projective(p1=1, p2=1, q2=1)
    H = g.projective(p0=-p-t-u, q0=-t-x)
    P = g.projective(p0=w, p1=u, p2=v, q0=z, q1=x, q2=y)
    L = g.projective(p0=-r*(2*t+3*x)/6)
    K = g.projective(p0=(-2*p*u-2*p*x+2*t*u-2*t*v+2*r*z-u*x-y*x+x*x)/6,
                    p1=r*x/2, p2=r*(-u+y+x)/2,
                    q0=(2*p*x-2*t*u+u*x+y*x-x*x)/2, q2=-r*x/2)
    expected_U, expected_V = nb.matrices(base.E(1, 0), s.zeros(3), D, C, H, P, K, L)
    base.zero(U-expected_U)
    base.zero(V-expected_V)
    base.zero([B-(F*d*d-t*c+d*(p-t+u+y-x)+z/2)])
    print('Full constant Jordan input: 58 -> 37/83 -> 13/47; '
          'three checked pure powers -> complete closed 10/18 model: PASS', flush=True)
    return U, V, B, equations, (F, p, t, r, u, y, w, z, v, x)


def jordan_nonzero_branch(result=None):
    if result is None:
        result = jordan_closed_slice()
    U, V, B, equations, parameters = result
    F, p, t, r, u, y, w, z, v, x = parameters
    # Each necessity is an actual row in the remaining Jacobi ideal.
    # r!=0 is used only in the first three implications; the final step
    # uses the closed-point implication t^2=0 => t=0.
    for expression, variable, value in ((r*r*x, x, 0),
                                        (r*(u-y)**2, y, u),
                                        (r*u, u, 0), (t*t, t, 0)):
        assert rational_multiple_present(equations, expression)
        equations = [s.expand(f.subs(variable, value)) for f in equations]
        U, V, B = U.subs(variable, value), V.subs(variable, value), B.subs(variable, value)
    assert rational_multiple_present(equations, p*z)
    assert rational_multiple_present(equations, z*(3*F+r))
    wanted_ideal = s.groebner([p*z, z*(3*F+r)], p, F, r, z, v, w, domain=s.QQ)
    assert all(wanted_ideal.reduce(f)[1] == 0 for f in equations)
    expected = g.six([a, 1+a*(p+r*d)+r*z*a*a/3, 0,
                      c+d-b*p+a*(w+v*d)+r*z*a*b/3, d+z*a,
                      F*d*d+p*d+z/2])
    base.zero(regular.pi_matrix(U, V, B)-expected)
    print('Jordan r!=0 closed-point branch '
          'is exactly the six-parameter input with pz=z(3F+r)=0: PASS', flush=True)


def jordan_zero_branch(result):
    U, V, B, equations, parameters = result
    F, p, t, r, u, y, w, z, v, x = parameters
    U, V, B = U.subs(r, 0), V.subs(r, 0), B.subs(r, 0)
    equations = [s.expand(f.subs(r, 0)) for f in equations]
    pi = regular.pi_matrix(U, V, B)

    # F!=0: t=x=0 and y=u. The remaining equations then force u=z=0
    # at every closed point: if u!=0, pu^2=0 gives p=0, the z-row gives
    # z=0, and the quadratic row would give u^2=0, a contradiction.
    for expression in (F*t, F*x, F*(u-y)):
        assert rational_multiple_present(equations, expression)
    rule = {t: 0, x: 0, y: u}
    reduced = [s.expand(f.subs(rule, simultaneous=True)) for f in equations]
    for expression in (p*u*u, F*z+2*p*u/3-u*u/2, z*(p+2*u/3)):
        assert rational_multiple_present(reduced, expression)
    assert rational_multiple_present([f.subs(p, 0) for f in reduced], u*z)
    assert rational_multiple_present([f.subs({p: 0, z: 0}) for f in reduced], u*u)
    assert rational_multiple_present([f.subs(u, 0) for f in reduced], F*z)
    base.zero([f.subs({u: 0, z: 0}) for f in reduced])
    base.zero(pi.subs({t: 0, x: 0, y: 0, u: 0, z: 0}, simultaneous=True)
              -residual_family(p, 0, F, v, w))

    # F=0,t!=0: the exchanged boundary pencil has independent coefficients
    # even at exceptional parameter values. The target-origin evaluations
    # already have determinant 1, without using additional equations.
    eta = p-t+u+y-x
    linear_B = -t*c+eta*d+z/2
    phi, inverse = [linear_B, d, a, b], [c, d, (eta*b+z/2-a)/t, b]
    moved = -move(pi.subs(F, 0), phi, inverse)/t
    base.zero(s.Matrix(phi).subs(dict(zip(base.coords, inverse)), simultaneous=True)
              -s.Matrix(base.coords))
    base.zero([moved[0, 1]-a, moved[2, 3]+c/t])
    boundary = s.Matrix([moved[0, 2], moved[0, 3]]).subs(a, 0)
    base.zero(boundary.diff(b, 2))
    values = boundary.subs({c: 0, d: 0})
    base.zero(values-s.Matrix([-1, -b-z/(2*t)]))
    assert values.subs(b, 0).row_join(values.diff(b)).det() == 1

    # F=t=0: exact ideal consequences, followed by the sole additional
    # closed-point step pu^2=0 => pu=0. This is not an assertion of radicality.
    reduced = [s.expand(f.subs({F: 0, t: 0})) for f in equations]
    variables = (p, u, y, w, z, v, x)
    ideal = s.groebner(reduced, *variables, domain=s.QQ)
    for expression in (p*x, x*(u+y-x), p*u*u):
        assert ideal.reduce(expression)[1] == 0
    compact = [p*x, p*u, x*(u+y-x), u*u-u*x+x*v-2*p*y,
               z*(6*p+3*u+y-2*x)-2*x*w]
    actual = s.groebner(reduced+[p*u], *variables, domain=s.QQ)
    expected = s.groebner(compact, *variables, domain=s.QQ)
    assert list(actual) == list(expected)
    base.zero(pi.subs({F: 0, t: 0, u: 0, x: 0, y: 0, z: 0}, simultaneous=True)
              -residual_family(p, 0, 0, v, w))

    # p=0,x=0 gives u=0 and yz=0. Its y=0 part is exactly Omega(r=0).
    base.zero(pi.subs({F: 0, t: 0, p: 0, x: 0, u: 0, y: 0}, simultaneous=True)
              -family(0, z, v, w))
    special = pi.subs({F: 0, t: 0, p: 0, x: 0, u: 0, z: 0}, simultaneous=True)
    base.zero(base.jacobi(special))
    base.zero(special-g.six([a, 1, 0, c+d+a*(v*d+w), d*(1+y*a), y*d]))
    flipped = -move(special, [d, c, a, b], [c, d, b, a])/y
    base.zero([flipped[0, 1]-a, flipped[0, 2].subs(a, 0),
               flipped[0, 3].subs(a, 0)])

    # p=0,x!=0 determines y,v,w and leaves z=2beta arbitrary.
    beta = s.symbols('beta')
    final_rule = {p: 0, F: 0, t: 0, y: x-u,
                  v: u-u*u/x, w: beta*(2*u/x-1), z: 2*beta}
    final = pi.subs(final_rule, simultaneous=True)
    base.zero([f.subs(final_rule, simultaneous=True) for f in equations])
    base.zero(move(final, [a, b, c-u*d/x, d], [a, b, c+u*d/x, d])
              -constant_pure_pencil(x, beta, 0))
    print('Jordan r=0: all F!=0 reductions; every t!=0 independent boundary '
          'pencil; exact closed-point five-equation ideal; J1, Omega, zero-boundary '
          'and constant-pure Xi subcases: PASS', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    args = parser.parse_args()
    pi, parameters = universal()
    certificates(pi, parameters, args.certificates)
    adjacent_branch()
    residual_membership()
    constant_pure_membership()
    closed = jordan_closed_slice()
    jordan_nonzero_branch(closed)
    jordan_zero_branch(closed)


if __name__ == '__main__':
    main()
