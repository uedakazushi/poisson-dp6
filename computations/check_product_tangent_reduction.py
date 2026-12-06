"""Exact certificates for the tangent-field reduction on P2 x P2.

Place beside check_product.py and check_product_bipure.py. Standard Python only.
The classification proof is product_bipure_tangent_reduction.tex; these checks
verify the nilpotent slice, the explicit linear deformation to the opposite
semisimple slice, and the four elementary fixed-field kernels.
"""
import check_product as p
from check_product_bipure import vector_bivector, coefficient_matrix


def stable_triple_line_example():
    """Both pure cubics may be triple lines even when H0(F)=0."""
    from check_product_net import gaussian, pfaffian
    one = p.mon(p.ZERO)
    a, b, c, d = [p.variable(i) for i in range(4)]
    fs = [p.add(one, p.mul(a, c)), p.add(p.add(c, p.mul(a, d)), b),
          p.add(d, p.mul(b, c), -1)]
    point = gaussian(fs)
    assert not p.jacobi(point) and not pfaffian(point)
    co = p.coordinates(point)
    assert co[:10] == [1] + [0] * 9
    assert co[74:] == [0] * 9 + [1]
    mixed = [co[10 + 8 * i:18 + 8 * i] for i in range(8)]
    assert p.det_mod(mixed) == 98
    tangent = coefficient_matrix([p.flat(vector_bivector(v, point)) for v in p.V])
    rc = p.rank_certificate(tangent)
    assert rc[0] == 16 and rc[3] == 2
    print('stable triple-line/triple-line net: pure A=1, B=c^3; '
          'mixed rank 8 (det mod101=98), no tangent global field '
          '(rank16 minor mod101=2)')
    return rc


def family(parameters, epsilon=0):
    q0, q1, q2, t0, t1, t2, theta, l00, l10, l01, l11 = parameters
    one = p.mon(p.ZERO)
    a, b, c, d = [p.variable(i) for i in range(4)]
    Q = p.add(p.add(p.mon(p.ZERO, q0), b, q1), p.mul(b, b), q2)
    T = p.add(p.add(p.mon(p.ZERO, t0), d, t1), p.mul(d, d), t2)
    H = p.add(p.add(p.mon(p.ZERO, theta), b, q2), d, t2)
    L = p.add(p.add(p.add(p.mon(p.ZERO, l00), b, l10), d, l01),
              p.mul(b, d), l11)
    s, u = p.add(one, a, epsilon), p.add(one, c, -epsilon)
    factor = p.add(p.add(c, a, -1), p.mul(a, c), epsilon)
    raw = {(0, 1): p.mul(s, Q), (2, 3): p.mul(u, T),
           (0, 3): p.mul(s, T),
           (1, 2): {e: -value for e, value in p.mul(u, Q).items()},
           (0, 2): p.add(p.mul(factor, H), L)}
    return {ij: poly for ij, poly in raw.items() if poly}


def constraints(z, pi, eigenvalue=0):
    out = {(0, key, e): value
           for (key, e), value in p.flat(vector_bivector(z, pi)).items()}
    derivative = p.sum_objects([(1, p.lie_derivative(z, pi)),
                                (-eigenvalue, pi)])
    out.update({(1, key, e): value
                for (key, e), value in p.flat(derivative).items()})
    return out


def main(show=False):
    unit = [[int(i == j) for i in range(11)] for j in range(11)]
    nilpotent = p.vector_sum([(1, p.VX[2]), (1, p.VY[2])])
    basis = [family(row) for row in unit]
    certificates = []
    bm = p.columns_to_matrix([p.coordinates(pi) for pi in basis])
    br = p.rank_certificate(bm)
    assert br[0] == 11
    certificates.append(('nilpotent basis', br))

    # Both Z_epsilon and pi_epsilon have degree at most one in epsilon.
    # Vanishing at 0,+1,-1 certifies every coefficient of their degree-two
    # tangency and invariance identities.  The same applies to Jacobi.
    for parameters in unit:
        p0, p1, pm = [family(parameters, e) for e in (0, 1, -1)]
        assert not p.sum_objects([(1, p1), (1, pm), (-2, p0)])
        for e, pi in [(0, p0), (1, p1), (-1, pm)]:
            z = p.vector_sum([(1, p.VX[2]), (1, p.VY[2]),
                              (e, p.VX[0]), (-e, p.VY[0])])
            p.coordinates(pi)  # Certifies that the displayed formula is global.
            assert not constraints(z, pi)
            assert not p.jacobi(pi)
    # Polarization certifies Jacobi for arbitrary coefficients of the slice.
    for left in basis:
        for right in basis:
            assert not p.jacobi_derivative(left, right)
    print('nilpotent invariant tangent slice: 11 independent global vectors; '
          'all Jacobi polarizations vanish over Z')
    print('linear deformation to the opposite semisimple slice: '
          'tangency and invariance identities verified over Z[epsilon]')

    cases = [
        ('opposite semisimple', [(1, p.VX[0]), (-1, p.VY[0])], 0, 73),
        ('equal semisimple, eigenvalue zero', [(1, p.VX[0]), (1, p.VY[0])], 0, 77),
        ('equal semisimple, eigenvalue one', [(1, p.VX[0]), (1, p.VY[0])], 1, 80),
        ('semisimple-nilpotent', [(1, p.VX[0]), (1, p.VY[2])], 0, 77),
        ('nilpotent-nilpotent', [(1, p.VX[2]), (1, p.VY[2])], 0, 73),
    ]
    for name, terms, eigenvalue, expected in cases:
        z = p.vector_sum(terms)
        matrix = coefficient_matrix([constraints(z, pi, eigenvalue)
                                     for pi in p.BASIS])
        rc = p.rank_certificate(matrix)
        assert rc[0] == expected
        certificates.append((name, rc))
        tangent = coefficient_matrix([p.flat(vector_bivector(z, pi))
                                      for pi in p.BASIS])
        tr = p.rank_certificate(tangent)
        assert tr[0] == 65
        print(name + ': constraint rank >= ' + str(expected) +
              '; tangent rank >= 65; minors mod101 = ' +
              str(rc[3]) + ', ' + str(tr[3]))
        if name == 'nilpotent-nilpotent':
            assert p.annihilates(matrix, bm)
            print('nilpotent slice exact constraint rank = 73, kernel dimension = 11')
    certificates.append(('stable triple-line tangent fields', stable_triple_line_example()))
    if show:
        for name, rc in certificates:
            print(name + ': rows = ' + str(rc[1]))
            print(name + ': columns = ' + str(rc[2]))


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
