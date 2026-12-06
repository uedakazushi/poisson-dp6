"""Stable nets with both pure cubics a double line plus a distinct line.

Three representatives exhaust this stratum up to G and nonzero scalar.
The normal-form proof is product_net_double_line.tex. Standard Python only.
"""
import check_product as p
import check_product_net as n
from check_product_plucker import rref_rank_exact


def representatives():
    one = p.mon(p.ZERO)
    a, b, c, d = [p.variable(i) for i in range(4)]
    am1 = p.add(a, one, -1)
    first = [p.add(a, p.mul(b, c)),
             p.add(p.add(p.add(c, b, -1), p.mul(b, c)),
                   p.mul(p.add(am1, b), d)),
             p.add(b, p.mul(p.add(one, b, -1), d))]
    second = [a, p.add(c, p.mul(am1, d)), p.add(b, d)]
    third = [p.add(a, p.mul(b, d)),
             p.add(p.add(c, b, -1), p.mul(p.add(am1, b, 2), d)), d]
    return [('D8', first, 8, (48, 4)), ('D4a', second, 4, (40, 98)),
            ('D4b', third, 4, (12, 93))]


def main(show=False):
    certificates = []
    expected_B = [[0, 0, 0, 0, -1, 2, -1, 0, 0, 0],
                  [0, 1, 0, 0, -1, 0, 0, 0, 0, 0],
                  [0, -1, 2, -1, 0, 0, 0, 0, 0, 0]]
    for number, (name, fs, mixed_rank, residues) in enumerate(representatives()):
        point = n.gaussian(fs)
        assert not p.jacobi(point) and not n.pfaffian(point)
        co = p.coordinates(point)
        assert co[:10] == [0, 0, 0, 0, 1, 0, 0, 0, 0, 0]
        assert co[74:] == expected_B[number]
        mixed = [co[10 + 8 * i:18 + 8 * i] for i in range(8)]
        assert rref_rank_exact([{j: c for j, c in enumerate(row) if c}
                                for row in mixed]) == mixed_rank
        tangent = n.coefficient_matrix([p.flat(n.vector_bivector(v, point))
                                         for v in p.V])
        rt = p.rank_certificate(tangent)
        assert rt[0] == 16
        J = p.derivative_matrix(point)
        exponents = [(i, j, k, l) for i, j in p.MONOMS for k, l in p.MONOMS]
        columns = [p.add(n.pfaffian(p.sum_objects([(1, point), (1, q)])),
                         n.pfaffian(q), -1) for q in p.BASIS]
        JP = J + [[col.get(e, 0) for col in columns] for e in exponents]
        parameters = []
        for i in range(3):
            for mono in n.BILINEAR:
                replaced = fs[:]
                replaced[i] = mono
                parameters.append(n.gaussian(replaced))
        D = p.columns_to_matrix([p.coordinates(v) for v in parameters])
        assert p.annihilates(JP, D)
        rj, rd = p.rank_certificate(JP), p.rank_certificate(D)
        assert (rj[0], rd[0], rj[3], rd[3]) == (65, 19) + residues
        certificates.extend([(name + ' tangent global fields', rt),
                             (name + ' Jacobi+Pfaffian', rj),
                             (name + ' net differential', rd)])
        print(name + ': mixed rank ' + str(mixed_rank) + '; no global tangent field; '
              'rank(J,dPf)=65, rank(Dnet)=19, product zero over Z; '
              'mod101 minors ' + str((rj[3], rd[3], rt[3])))
    if show:
        for label, certificate in certificates:
            print(label, certificate)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
