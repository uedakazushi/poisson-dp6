"""Three-dimensional compatible family giving two 16-dimensional components.

Place beside check_product.py. Standard Python only. All family identities are
verified over Z; exact dimensions follow from complementary minors mod 101.
"""
import check_product as p


def scalar_multiply(poly, bivector):
    return {ij: p.mul(poly, coefficient) for ij, coefficient in bivector.items()
            if p.mul(poly, coefficient)}


def family_basis():
    hx = p.vector_sum([(-1, p.VX[0]), (-2, p.VX[1])])
    ex = p.vector_sum([(1, p.VX[2]), (1, p.VX[5])])
    ey = p.VY[2]
    A0 = p.wedge(hx, ex)
    C0 = p.sum_objects([(1, scalar_multiply(p.variable(0), A0)),
                        (-1, p.wedge(hx, p.VY[0]))])
    C1 = p.sum_objects([(-1, scalar_multiply(p.variable(2), p.wedge(p.VY[1], ey))),
                        (1, p.wedge(hx, p.VY[1]))])
    D = p.wedge(ex, ey)
    return [C0, C1, D]


def pfaffian(pi):
    return p.add(p.add(p.mul(pi.get((0, 1), {}), pi.get((2, 3), {})),
                       p.mul(pi.get((0, 2), {}), pi.get((1, 3), {})), -1),
                 p.mul(pi.get((0, 3), {}), pi.get((1, 2), {})))


def main(show=False):
    basis = family_basis()
    for left in basis:
        p.coordinates(left)
        assert not p.jacobi(left)
        for right in basis:
            assert not p.jacobi_derivative(left, right)
    print('conic-triangle family: all Jacobi coefficients vanish over Z')
    point = p.sum_objects(zip([1, 3, 1], basis))
    assert p.analyze('L_CT', point, basis, expected=16,
                     show=show) == (68,16,12,26)
    co = p.coordinates(point)
    assert co[:10] == [0, 0, 0, 0, 0, 2, 0, 0, 0, -1]
    assert co[74:] == [0, 0, 0, 0, 0, 3, 0, 0, 0, 0]
    mixed = [co[10 + 8 * i:18 + 8 * i] for i in range(8)]
    assert p.rank_certificate(mixed)[0] == 2
    a, b, c, d = [p.variable(i) for i in range(4)]
    predicted = p.mul(p.mul(p.mon(p.ZERO, 3), d),
                      p.mul(p.add(p.add({}, b, 2), p.mul(a, a), -1),
                            p.add(p.mul(a, c), p.mon(p.ZERO))))
    assert pfaffian(point) == predicted
    assert predicted
    print('mixed rank 2, generic Poisson rank 4; pure cubics '
          'a(2b-a^2) and 3cd')

    hx = p.vector_sum([(-1, p.VX[0]), (-2, p.VX[1])])
    ex = p.vector_sum([(1, p.VX[2]), (1, p.VX[5])])
    ey = p.VY[2]
    # Both pi_aff(mu) and C_mu are affine-linear in mu. Three evaluations
    # certify each coefficient of their quadratic compatibility identity.
    for mu in (0, 1, -1):
        hy = p.vector_sum([(-1, p.VY[0]), (mu, p.VY[1])])
        h = p.vector_sum([(1, hx), (1, hy)])
        e = p.vector_sum([(1, ex), (1, ey)])
        affine = p.wedge(h, e)
        Cmu = p.sum_objects([(1, basis[0]), (mu, basis[1])])
        assert not p.jacobi(affine)
        assert not p.jacobi_derivative(affine, Cmu)
        generator = p.vector_sum([(1,ex),(-1,ey)])
        assert p.lie_derivative(generator,Cmu) == affine
        assert p.lie_derivative(generator,affine) == p.sum_objects([(-2,basis[2])])
        assert not p.lie_derivative(generator,basis[2])
    print('principal-minimal affine boundary pi_aff+t C_mu: '
          'Jacobi and exponential-conjugacy identities verified over Z[mu,t]')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
