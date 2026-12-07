"""Three components of the fixed A=B=0 Poisson scheme.

2026-12-07 / v0.37. These are components of the 64-variable pure-mixed
subscheme, not additional components of the full 84-variable Poisson scheme.
Exact complementary rank certificates also show that the pure-mixed scheme
is smooth of dimension 16 at a general SS point and dimension 9 at Casimir.
"""
from argparse import ArgumentParser
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product as e
import check_product_puremixed_ss as ss


def certify(name, point, parameters, jrank, drank, jminor, dminor,
            mixed_rank, show=False):
    assert not e.jacobi(point)
    coordinates = e.coordinates(point)
    assert not any(coordinates[:10] + coordinates[74:])
    assert s.Matrix(8, 8, coordinates[10:74]).rank() == mixed_rank
    J = s.Matrix(e.derivative_matrix(point))[:, 10:74]
    full_D = s.Matrix(e.parameter_matrix(point, parameters))
    assert full_D[:10, :] == s.zeros(10, full_D.cols)
    assert full_D[74:, :] == s.zeros(10, full_D.cols)
    D = full_D[10:74, :]
    assert J*D == s.zeros(160, D.cols)
    assert jrank + drank == 64
    for label, matrix, rank, minor in [
            ('J0', J, jrank, jminor), ('D0', D, drank, dminor)]:
        assert all(q.q == 1 for q in matrix)
        values = [[int(q) for q in row] for row in matrix.tolist()]
        actual = e.rank_certificate(values)
        assert actual[0] == rank and actual[3] == minor
        assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank
        print(f'{name}: {label} QQ rank {rank}, minor {minor} mod101 PASS')
        if show:
            print(' rows:', actual[1])
            print(' columns:', actual[2])


def main(show=False):
    toric = [e.wedge(e.VX[i], e.VY[j]) for i in range(2) for j in range(2)]
    for i, left in enumerate(toric):
        assert not e.jacobi(left)
        for right in toric[i+1:]:
            assert not e.jacobi_derivative(left, right)
    point = e.sum_objects(zip([2, 3, 5, 7], toric))
    certify('Cartan component', point, toric, 48, 16, 59, 37, 2, show)

    family = ss.family().subs({ss.u: 0, ss.v: 0})
    ss.zero(ss.jacobi(family))
    a, b, c, d = ss.COORDS
    pf = family[0, 1]*family[2, 3] - family[0, 2]*family[1, 3] + family[0, 3]*family[1, 2]
    ss.zero([pf + b*d*(ss.kappa+ss.w*b*d)*(ss.lam*a*c+ss.mu*b*d)])
    for wvalue, name, jminor, dminor, mixed in [
            (7, 'F4 pure-zero component', 64, 42, 4),
            (0, 'SS pure-zero smooth point', 35, 71, 3)]:
        rule = {ss.lam: 2, ss.kappa: 3, ss.mu: 5, ss.w: wvalue}
        point = ss.dictionary(family, rule)
        parameters = [ss.dictionary(family.diff(x), rule)
                      for x in [ss.lam, ss.kappa, ss.mu, ss.w]]
        certify(name, point, parameters, 48, 16, jminor, dminor, mixed, show)

    casimir, diagonal = e.casimir_example()
    assert all(not e.lie_derivative(z, casimir) for z in diagonal)
    certify('Casimir pure-zero component', casimir, [casimir],
            55, 9, 100, 97, 8, show)
    assert s.Matrix(e.parameter_matrix(casimir, [])).rank() == 8
    L = 1+a*c+b*d
    C = s.zeros(4)
    for ij, value in zip([(0, 2), (0, 3), (1, 2), (1, 3)],
                         [L*(1+a*c), L*a*d, L*b*c, L*(1+b*d)]):
        C[ij], C[ij[::-1]] = value, -value
    assert ss.dictionary(C) == casimir
    assert s.expand(C[0, 2]*C[1, 3]-C[0, 3]*C[1, 2]-L**3) == 0
    print('PASS: universal families, three fixed-pure components, SS and Casimir smoothness.')


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
