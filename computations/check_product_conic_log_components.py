"""Two 16-dimensional components with mixed rank three (standard Python).

The compatible line q0 + t*q1 joins the secant and tangent conic-line
models. All identities are checked over Z; complementary minors modulo
101, together with the integral identity J D = 0, certify exact ranks.
"""
import check_product as p


def family_basis():
    x, y = p.VX, p.VY
    a, b, c, d = [p.variable(i) for i in range(4)]
    ex = p.vector_sum([(1, x[2]), (2, x[5])])
    hx = p.vector_sum([(1, x[0]), (2, x[1])])
    fx = p.vector_sum([(2, x[6]), (-1, x[4])])
    pure = {(0, 1): p.add(p.add({}, b, 2), p.mul(a, a), -2),
            (2, 3): p.add(d, p.mul(c, p.mul(d, d)), 2)}
    q0 = p.sum_objects([(1, pure), (-1, p.wedge(ex, y[1])),
                        (2, p.wedge(hx, y[7])),
                        (2, p.wedge(fx, y[4]))])
    q1 = p.sum_objects([(2, p.BASIS[2]), (-2, p.BASIS[8]),
                        (1, p.BASIS[43]), (-2, p.BASIS[59]),
                        (1, p.BASIS[82])])
    return q0, q1


def pfaffian(pi):
    return p.add(p.add(p.mul(pi.get((0, 1), {}), pi.get((2, 3), {})),
                       p.mul(pi.get((0, 2), {}), pi.get((1, 3), {})), -1),
                 p.mul(pi.get((0, 3), {}), pi.get((1, 2), {})))


def bracket(u, v):
    out = {}
    for i in range(4):
        term = {}
        for j in range(4):
            term = p.add(term, p.mul(u.get(j, {}), p.deriv(v.get(i, {}), j)))
            term = p.add(term, p.mul(v.get(j, {}), p.deriv(u.get(i, {}), j)), -1)
        if term:
            out[i] = term
    return out


def main(show=False):
    q0, q1 = family_basis()
    assert not p.jacobi(q0) and not p.jacobi(q1)
    assert not p.jacobi_derivative(q0, q1)
    p.coordinates(q0)
    p.coordinates(q1)
    print('Q_sr: every coefficient of Jacobi(q0+t*q1) vanishes over Z')

    a, b, c, d = [p.variable(i) for i in range(4)]
    one = p.mon(p.ZERO)
    prefactor = p.mul(p.add(p.add({}, b, 2), p.mul(a, a), -2), d)
    g0 = p.add(p.add(one, p.mul(b, p.mul(d, d)), 4), p.mul(a, d), -4)
    g1 = p.add(p.add(p.mul(c, c), b), p.mul(b, p.mul(c, d)), 4)
    g2 = p.mul(b, p.mul(c, c))
    p0, p2 = pfaffian(q0), pfaffian(q1)
    p1 = p.add(p.add(pfaffian(p.sum_objects([(1, q0), (1, q1)])), p0, -1), p2, -1)
    assert [p0, p1, p2] == [p.mul(prefactor, g) for g in (g0, g1, g2)]
    assert p0
    print('universal Pfaffian factorization verified over Z[t]')

    x, y = p.VX, p.VY
    ex = p.vector_sum([(1, x[2]), (2, x[5])])
    hx = p.vector_sum([(1, x[0]), (2, x[1])])
    fx = p.vector_sum([(2, x[6]), (-1, x[4])])
    assert bracket(hx, ex) == p.vector_sum([(-1, ex)])
    assert bracket(hx, fx) == fx
    assert bracket(ex, fx) == p.vector_sum([(2, hx)])
    assert bracket(y[1], y[7]) == y[7]
    assert bracket(y[1], y[4]) == y[4]
    assert not bracket(y[7], y[4])
    print('mixed supports: sl2 and the scalar semidirect product C acting on C^2')

    secant = p.sum_objects([(1, q0), (1, q1)])
    assert p.analyze('Q_sr secant orbit', secant, [secant], expected=16,
                     show=show) == (68, 16, 43, 75)
    assert p.analyze('Q_sr tangent boundary', q0, [q0, q1], expected=16,
                     show=show) == (68, 16, 43, 26)
    for name, point in [('secant', secant), ('tangent', q0)]:
        co = p.coordinates(point)
        mixed = [co[10+8*i:18+8*i] for i in range(8)]
        assert p.rank_certificate(mixed)[0::3] == (3, 4)
        assert p.rank_certificate(p.parameter_matrix(point, []))[0] == 15
        print(name + ': mixed rank 3; G orbit dimension 15')
    assert p.rank_certificate(p.parameter_matrix(q0, [q0]))[0] == 15
    print('tangent boundary: G x C* orbit dimension 15, smooth component dimension 16')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
