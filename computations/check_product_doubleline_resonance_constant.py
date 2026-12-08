"""Minimal-residue resonance: a pair of transverse length-three components.

2026-12-08 / v0.46. Python 3 + SymPy; exact rational arithmetic.
The completed local ring and component statements use the geometric proof.
This file checks universal Jacobi/globality, the full constant-F branch
normalization, two universal transverse kernel sections, and all three
independent quadratic obstruction classes. No cached inputs are required.
"""
import argparse

import sympy as s
from sympy.polys.matrices import DomainMatrix

import check_product_doubleline_log_minimal as previous

base, regular, engine = previous.base, previous.regular, previous.engine
general = previous.general
a, b, c, d = base.coords
h, e = s.symbols('h e')
PARAMETERS = (h, e)
CERTIFICATION = {h: 3, e: 5}


def family():
    return general.six([
        a+e*a*a, 0, a, 1+c+a*c,
        b-d+a*(1+h*c), -c])


def swap(pi):
    permutation = (2, 3, 0, 1)
    moved = pi.subs({a: c, b: d, c: a, d: b}, simultaneous=True)
    return moved.extract(permutation, permutation)


def exact_rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def universal_directions():
    """Two fully specified rational sections in the standard 84-basis.

    Choose lexicographic independent columns at (h,e)=(3,5), then the
    lexicographic independent rows of that column matrix. For each of the
    two free columns 38,56 put its coordinate to one, all other free
    coordinates to zero, and solve the selected 65 equations. The remaining
    equations are then checked, rather than assumed.
    """
    J = s.Matrix(engine.derivative_matrix(regular.dictionary(family())))
    J0 = J.subs(CERTIFICATION)
    columns = J0.rref()[1]
    selected = J[:, list(columns)]
    rows = selected.subs(CERTIFICATION).T.rref()[1]
    free_columns = (38, 56)
    assert len(columns) == len(rows) == 65
    assert all(j not in columns for j in free_columns)
    augmented = selected[list(rows), :].row_join(-J[list(rows), list(free_columns)])
    reduced, pivots = DomainMatrix.from_Matrix(augmented).to_field().rref()
    assert pivots == tuple(range(65))
    solution = reduced.to_Matrix()[:, 65:]
    delta = s.zeros(84, 2)
    for j, free in enumerate(free_columns):
        delta[free, j] = 1
        for i, col in enumerate(columns):
            delta[col, j] = s.factor(solution[i, j])
    base.zero(J*delta)
    denominator = s.factor(s.lcm([s.denom(value) for value in delta]))
    assert denominator == 3*h*(2*e-1)
    return J, delta, rows, columns


def check_universal():
    pi = family()
    for value in (pi, swap(pi)):
        base.zero(base.jacobi(value))
        general.globality(value, PARAMETERS)
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    assert s.expand(pf-a*(1+(1-e)*a*c)) == 0
    # All mixed source fields lie in <E_x, d_b, a*d_b>.
    mixed = s.Matrix(8, 8, engine.coordinates(regular.dictionary(pi))[10:74])
    assert mixed[0, :] == mixed[1, :]
    assert all(mixed[i, j] == 0 for i in (2, 4, 6, 7) for j in range(8))
    assert exact_rank(mixed.subs(CERTIFICATION)) == 3
    print('Universal Jacobi/globality, Pfaffian, and mixed-rank-three support: PASS', flush=True)


def check_constant_branch():
    f, tau, u, r0, r1, w0, w1 = s.symbols('f tau u r0 r1 w0 w1')
    pi = previous.family(u+c, -1, f, tau*(c+u-f), r0+r1*c, w0+w1*c)
    base.zero(base.jacobi(pi))
    general.globality(pi, (f, tau, u, r0, r1, w0, w1))
    z = c+u-f
    w = w0+w1*(f-u)
    r = r0+r1*(f-u)
    beta = tau/w
    mu = -beta*r1/2
    nu = -beta*r-mu*f
    phi = s.Matrix([tau*a, beta*b, z/f, beta*d+mu*z+nu])
    inverse = {a: a/tau, b: b/beta, c: f*c-u+f,
               d: (d-mu*f*c-nu)/beta}
    jac = phi.jacobian(base.coords)
    moved = (jac*pi*jac.T/beta).subs(inverse, simultaneous=True)
    expected = family().subs({e: 0, h: f*(w1-tau*r1/2)/w})
    base.zero(moved-expected)
    base.zero(phi.subs(inverse, simultaneous=True)-s.Matrix(base.coords))
    source = s.diag(1, tau, beta)
    target = s.Matrix([[1, 0, 0], [(u-f)/f, 1/f, 0],
                       [mu*(u-f)+nu, mu, beta]])
    assert s.factor(source.det()-tau*beta) == 0
    assert s.factor(target.det()-beta/f) == 0
    print('Constant-F branch: exact dense product-projective normalization; '
          'exceptional coefficients follow by closure in the text: PASS', flush=True)


def certify(show=False):
    J, delta, rows, columns = universal_directions()
    point = regular.dictionary(family().subs(CERTIFICATION))
    directions = [regular.dictionary(family().diff(p).subs(CERTIFICATION))
                  for p in PARAMETERS]
    D = s.Matrix(engine.parameter_matrix(point, directions+[point]))
    J = J.subs(CERTIFICATION)
    epsilon = s.Matrix.hstack(*[
        previous.integral_vector(delta[:, j].subs(CERTIFICATION)) for j in range(2)])
    assert J*D == s.zeros(160, D.cols)
    assert J*epsilon == s.zeros(160, 2)
    obstructions = []
    for value in (epsilon[:, 0], epsilon[:, 1], epsilon[:, 0]+epsilon[:, 1]):
        bivector = engine.sum_objects(zip(value, engine.BASIS))
        obstructions.append(s.Matrix(engine.coordinates(
            engine.jacobi(bivector), engine.TARGET, engine.TKEYS)))
    O = s.Matrix.hstack(obstructions[0],
                       obstructions[2]-obstructions[0]-obstructions[1],
                       obstructions[1])
    for label, matrix, rank, minor in (
            ('J', J, 65, 15), ('D', D, 17, 50),
            ('[D|epsilon1,epsilon2]', D.row_join(epsilon), 19, 68),
            ('[J|three quadratic obstructions]', J.row_join(O), 68, 82)):
        assert exact_rank(matrix) == rank
        assert all(value.is_Integer for value in matrix)
        certificate = engine.rank_certificate(matrix.tolist())
        assert certificate[0] == rank and certificate[3] == minor
        print(label, 'QQ rank', rank, 'minor mod101', minor, flush=True)
        if show:
            print(' rows =', certificate[1])
            print(' cols =', certificate[2])
    if show:
        print('universal pivot rows =', rows)
        print('universal pivot columns =', columns)
        for j in range(2):
            print('integer transverse direction', j,
                  {i: value for i, value in enumerate(epsilon[:, j]) if value})
    print('Two universal kernel sections and three independent quadratic classes: PASS', flush=True)


def main(show=False):
    check_universal()
    check_constant_branch()
    certify(show)
    print('The completed local ring is C[[s_1,...,s_17,z_1,z_2]]/(z_1,z_2)^2 '
          'by the formal-family argument in the manuscript.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
