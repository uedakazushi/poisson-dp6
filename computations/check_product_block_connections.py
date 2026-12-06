"""Exact certificates for four 16-dimensional determinant-block components.

2026-12-06 / v0.21.  Standard Python only; place beside check_product.py.
The two-parameter expression is Poisson exactly when (2*r+1)*k = 0.
Every identity below is integral, not a floating-point sample check.
"""
import check_product as p
from check_product_net import gaussian


def family_basis():
    x, y = p.VX, p.VY
    a, b, c, d = [p.variable(i) for i in range(4)]
    one = p.mon(p.ZERO)
    base = p.sum_objects([
        (1, {(0, 1): p.add(p.mul(a, b), one, -1),
             (2, 3): p.mul(c, d)}),
        (-1, p.wedge(x[0], y[1])),
        (1, p.wedge(x[1], y[0])),
        (1, p.wedge(x[2], y[4])),
        (-1, p.wedge(x[3], y[5])),
    ])
    radial = p.vector_sum([(1, y[0]), (1, y[1])])
    delta = p.sum_objects([
        (1, {(2, 3): p.mul(c, d)}),
        (-1, p.wedge(x[0], radial)),
        (1, p.wedge(x[1], radial)),
    ])
    constant = {(2, 3): one}
    return base, delta, constant


def family(r, k=0):
    base, delta, constant = family_basis()
    return p.sum_objects([(1, base), (r, delta), (k, constant)])


def pfaffian(pi):
    return p.add(p.add(p.mul(pi.get((0, 1), {}), pi.get((2, 3), {})),
                       p.mul(pi.get((0, 2), {}), pi.get((1, 3), {})), -1),
                 p.mul(pi.get((0, 3), {}), pi.get((1, 2), {})))


def mixed(pi):
    co = p.coordinates(pi)
    return [co[10 + 8*i:18 + 8*i] for i in range(8)]


def certificate(name, matrix, rank, show=False):
    result = p.rank_certificate(matrix)
    assert result[0] == rank
    print(name + ': rank >= ' + str(rank) +
          '; minor mod101 = ' + str(result[3]))
    if show:
        print('  rows:', result[1])
        print('  cols:', result[2])
    return result


def main(show=False):
    base, delta, constant = family_basis()
    a, b, c, d = [p.variable(i) for i in range(4)]
    one = p.mon(p.ZERO)
    f = p.add(p.mul(a, b), one, -1)
    q1 = p.add(p.mul(a, c), d)
    q2 = p.add(c, p.mul(b, d))
    q = p.mul(q1, q2)

    # Universal Jacobi identity, determined by all six quadratic coefficients.
    assert not p.jacobi(base)
    assert not p.jacobi(delta)
    assert not p.jacobi(constant)
    assert not p.jacobi_derivative(base, delta)
    obstruction = p.jacobi_derivative(base, constant)
    assert obstruction == {(0, 2, 3): a,
                           (1, 2, 3): {e: -v for e, v in b.items()}}
    assert p.jacobi_derivative(delta, constant) == p.sum_objects([
        (2, obstruction)])
    print('Universal Jacobi = (2*r+1)*k*(a*d_acd - b*d_bcd).')

    # Universal Pfaffian identity, again checked coefficient by coefficient.
    assert not pfaffian(base) and not pfaffian(delta)
    assert not pfaffian(constant)
    assert pfaffian(p.sum_objects([(1, base), (1, delta)])) == {
        e: -v for e, v in q.items()}
    assert pfaffian(p.sum_objects([(1, base), (1, constant)])) == f
    assert not pfaffian(p.sum_objects([(1, delta), (1, constant)]))
    print('Universal Pfaffian = -r*(a*c+d)*(c+b*d) + k*(a*b-1).')

    # Explicit stabilizers give the upper bounds for isolated orbit ranks.
    x, y = p.VX, p.VY
    z1 = p.vector_sum([(1, x[0]), (-1, x[1]), (1, y[1])])
    z2 = p.vector_sum([(1, y[0]), (1, y[1])])
    for z in (z1, z2):
        assert not p.lie_derivative(z, base)
        assert not p.lie_derivative(z, delta)
    zres = p.vector_sum([(2, z1), (-1, z2)])
    assert not p.lie_derivative(zres, constant)
    print('Two independent generic stabilizers; one independent resonant stabilizer.')

    assert gaussian([one, q1, q2]) == base
    print('r=0 boundary equals the stated bilinear net exactly.')

    # Generic determinant-block component and its actual two parameters.
    generic = p.sum_objects([(1, base), (1, delta)])
    assert p.analyze('D_x at r=1', generic, [generic, delta],
                     expected=16, show=show) == (68, 16, 43, 97)
    certificate('D_x mixed support', mixed(generic), 4, show)
    certificate('D_x G orbit', p.parameter_matrix(generic, []), 14, show)

    # Clear denominators once: twice pi_{-1/2,k}.
    node = p.sum_objects([(2, base), (-1, delta)])
    resonant = p.sum_objects([(1, node), (2, constant)])
    assert p.analyze('D_x^res at k=1', resonant, [resonant],
                     expected=16, show=show) == (68, 16, 55, 45)
    certificate('D_x^res mixed support', mixed(resonant), 3, show)
    certificate('D_x^res G orbit', p.parameter_matrix(resonant, []), 15, show)

    # The two branches meet in a normal crossing, not merely a tangent excess.
    jac = p.derivative_matrix(node)
    family_tangent = p.parameter_matrix(node, [node, delta, constant])
    assert p.annihilates(jac, family_tangent)
    assert certificate('node Jacobi', jac, 67, show)[3] == 78
    assert certificate('node full tangent', family_tangent, 17, show)[3] == 73
    assert certificate('node G*scale orbit',
                       p.parameter_matrix(node, [node]), 15, show)[3] == 28
    cross = p.coordinates(p.jacobi_derivative(delta, constant),
                          p.TARGET, p.TKEYS)
    augmented = [row + [v] for row, v in zip(jac, cross)]
    assert certificate('node nonzero quadratic obstruction', augmented,
                       68, show)[3] == 55
    print('Exact ranks: generic/resonant J=68, family=16; node J=67, tangent=17.')
    print('Node quadratic cross term is nonzero in coker(J).')
    print('Hence completed local ring is C[[z_1,...,z_15,u,v]]/(u*v).')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
