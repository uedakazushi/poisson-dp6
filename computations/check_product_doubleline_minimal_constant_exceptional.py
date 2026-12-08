"""A smooth open-orbit pair from the constant minimal Jordan boundary.

2026-12-08 / v0.51. Python 3 + SymPy. Universal identities, globality,
full 84-direction Jacobi certificates, and actual group/scale directions.
No saved elimination input is required. Component separation is proved
by pure types and the closed Poisson-simple-line incidence in the paper.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_nonzero_boundary as nb
from check_product_triangle_zero_pure_components import integer_columns
from check_product_doubleline_minimal_constant import (
    reduce_constants, rational_multiple_present)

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
    """A useful complete family, without asserting exhaustion of all Jordan inputs."""
    p, r, F, v, w, z = s.symbols('p r F v w z')
    pi = g.six([a, 1+a*(p+r*d)+r*z*a*a/3, 0,
                c+d-b*p+a*(w+v*d)+r*z*a*b/3, d+z*a,
                F*d*d+p*d+z/2])
    wanted = [0, 0, 0, a*z*(6*F*d+2*r*d+9*p)/3]
    base.zero([x-y for x, y in zip(base.jacobi(pi), wanted)])
    base.zero(pi.subs({p: 0, F: -r/3}, simultaneous=True)-family(r, z, v, w))
    base.zero(base.jacobi(pi.subs(z, 0)))
    print('Adjacent six-parameter input: exact conditions pz=z(3F+r)=0; '
          'the component family includes all r=0 or z=0 limits: PASS', flush=True)


def jordan_nonzero_branch():
    """All closed Jordan points where the coefficient r of d in D_c is nonzero.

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
    print('Full constant Jordan input: 58 -> 37/83 -> 13/47; '
          'three checked pure powers -> 10/18; r!=0 closed-point branch '
          'is exactly the six-parameter input with pz=z(3F+r)=0: PASS', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    args = parser.parse_args()
    pi, parameters = universal()
    certificates(pi, parameters, args.certificates)
    adjacent_branch()
    jordan_nonzero_branch()


if __name__ == '__main__':
    main()
