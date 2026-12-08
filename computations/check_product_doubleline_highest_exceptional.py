"""Regular-P exceptional branches: double open orbits and R_cc.

2026-12-08 / v0.50. Python 3 + SymPy. Universal identities, exact full
Jacobi certificates, nonzero quadratic obstruction, legal normalization
and factor exchange, symmetric normal form and twisted cotangent bracket.
Local rings also use the relative arguments in
product_doubleline_highest_exceptional.tex.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_highest_regular_p as r
from check_product_doubleline_highest_proportional import move
from check_product_triangle_zero_pure_components import integer_columns

g, base, regular, engine = r.g, r.base, r.regular, r.engine
a, b, c, d = base.coords


def b_extra_family():
    y, rr, z, w = parameters = s.symbols('y rr z w')
    data = r.model(0, 4, y, -rr*(y+rr)/4, 0, rr/2, z, w,
                   0, rr, -4)
    return r.bivector(data), parameters


def b_extra_universal_family():
    pi, parameters = b_extra_family()
    y, rr, z, w = parameters
    base.zero(base.jacobi(pi))
    g.globality(pi, parameters)
    pf = s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])
    base.zero([pf-a*(a*a+(y+2*rr)*(a-c+rr/4)),
               pi[2, 3]-(2*c-rr/2)*(2*c+(y+rr)/2)])
    assert pf.coeff(a, 3) == 1
    # All mixed target fields lie in <d_c,d_d,c*d_d,c*d_c>.
    target_span = s.Matrix.hstack(*(g.projective(**kw).reshape(9, 1)
        for kw in ({'p0': 1}, {'q0': 1}, {'q1': 1}, {'p1': 1})))
    assert target_span.rank() == 4
    D, C, H, BB = r.model(0, 4, y, -rr*(y+rr)/4,
                          0, rr/2, z, w, 0, rr, -4)
    for M in (D, C, H, r.P, r.K):
        assert s.Matrix.hstack(target_span, M.reshape(9, 1)).rank() == 4
    permutation = (2, 3, 0, 1)
    swapped = pi.subs({a: c, b: d, c: a, d: b}, simultaneous=True).extract(
        permutation, permutation)
    base.zero(base.jacobi(swapped))
    g.globality(swapped, parameters)
    print('Exceptional B(s=2): universal four-parameter Jacobi/globality, '
          'Pfaffian, pure factors, mixed support <=4, and factor exchange: PASS', flush=True)
    return pi.subs({y: 0, rr: 2, z: 0, w: 1})


def b_extra_transverse_direction():
    return g.six([
        -(4*a*a-24*a*b-4*a+1)/24,
        a*(a-6*c-1)/4,
        (6*a*c-36*a*d+a-2*c-3)/24,
        (3*a*b-a*c-12*b*c+6*b-4*c-6*d)/12,
        -(2*a*d-12*b*c+24*b*d-5*b)/24,
        d])


def b_extra_local_double(point_matrix, show=False):
    point = regular.dictionary(point_matrix)
    delta = b_extra_transverse_direction()
    delta_dict = regular.dictionary(delta)
    delta_vector = s.Matrix(engine.coordinates(delta_dict))
    obstruction = s.Matrix(engine.coordinates(engine.jacobi(delta_dict),
                                             engine.TARGET, engine.TKEYS))
    J = s.Matrix(engine.derivative_matrix(point))
    G = s.Matrix(engine.parameter_matrix(point, []))
    D = s.Matrix(engine.parameter_matrix(point, [point]))
    base.zero(J*delta_vector)
    assert J*D == s.zeros(160, 17)
    matrices = [
        ('J', J, 67), ('G', G, 15), ('G+scale', D, 16),
        ('G+scale+delta', D.row_join(delta_vector), 17),
        ('J+quadratic_obstruction', J.row_join(obstruction), 68)]
    certificates = []
    for name, matrix, wanted_rank in matrices:
        assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == wanted_rank
        certificate = engine.rank_certificate(r.integer_columns(matrix))
        assert certificate[0] == wanted_rank
        certificates.append(certificate[3])
        if show:
            print(name, certificate, flush=True)
    assert certificates == [99, 2, 33, 32, 72]
    mixed = s.Matrix(8, 8, engine.coordinates(point)[10:74])
    assert mixed.rank() == 4
    print('Exact ranks J67 / G15 / GS16 / GS+delta17 / J+obs68; '
          f'minors mod101={certificates}; mixed rank four: PASS', flush=True)


def concurrent_family(e, F, Z, W):
    return g.six([a+e*a**3, 0, a*(a+c), a+c,
                  Z+W*c-d+a*(b+c)+2*b*c, F-c*c])


def symmetric(u, v, k):
    """Symmetric normal form of the same R_cc component."""
    return g.six([a*a+u, 0, a*c+1, -a*c-1,
                  a*d-b*c+k, c*c+v])


def c_exceptional(y, f, z, w):
    return g.six([a, 0, a*(a-y/2+c), a-y/2+c,
                  z+w*c-d+b*(-y+2*c)+a*(b+c), -c*c+y*c+f])


def exact_rank(M):
    return DomainMatrix.from_Matrix(s.Matrix(M)).convert_to(s.QQ).rank()


def universal_and_membership():
    e, F, Z, W, y, f, z, w = s.symbols('e F Z W y f z w')
    pi = concurrent_family(e, F, Z, W)
    base.zero(base.jacobi(pi))
    g.globality(pi, (e, F, Z, W))
    pf = s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])
    base.zero([pf-a*(F+(1+e*F)*a*a+2*a*c-e*a*a*c*c)])
    assert pf.coeff(a, 2).coeff(c, 1) == 2
    u, v, h = s.symbols('u v h')
    local = s.cancel(v**3*pf.subs({a: u, c: 1/v}, simultaneous=True))
    initial = F*v*v+2*u*v-e*u*u
    base.zero([local-u*v*(initial+(1+e*F)*u*u*v*v),
               s.discriminant(initial.subs(v, 1), u)-4*(1+e*F)])
    # Four target fields bound the mixed rank on the entire family.
    X = s.Matrix([a*a, a*b+Z])
    Y = s.Matrix([0, a])
    U = s.Matrix([a, a+2*b+W])
    V = s.Matrix([0, 1])
    K = s.Matrix([0, 1])
    Q = s.Matrix([0, c])
    C = s.Matrix([1, 0])
    H = s.Matrix([c, -d])
    mixed = X*K.T+Y*C.T+U*Q.T+V*H.T
    base.zero(pi[:2, 2:]-mixed)
    # Constant minors prove that both supports are independent for every
    # Z,W, not just over their function field. Thus mixed rank is always 4.
    source_minor = s.Matrix([
        [s.Poly(field[component], a, b).coeff_monomial(monomial)
         for field in (X, Y, U, V)]
        for component, monomial in ((0, a*a), (0, a), (1, a), (1, 1))])
    target_minor = s.Matrix([
        [s.Poly(field[component], c, d).coeff_monomial(monomial)
         for field in (K, C, Q, H)]
        for component, monomial in ((0, 1), (0, c), (1, 1), (1, c))])
    base.zero([source_minor.det()+1, target_minor.det()+1])

    initial = c_exceptional(y, f, z, w)
    base.zero(base.jacobi(initial))
    shifted = move(initial, [a, b, c-y/2, d-y*c/2+y*y/8],
                   [a, b, c+y/2, d+y*c/2+y*y/8])
    base.zero(shifted-concurrent_family(
        0, f+y*y/4, z+w*y/2-y*y/8, w-y))
    print('Universal four-parameter Jacobi/globality, mixed rank exactly four, '
          'Pfaffian, and all-parameter C-extra normalization: PASS')


def symmetric_coordinates_and_cotangent():
    u, v, k, Z = s.symbols('u v k Z')
    family = symmetric(u, v, k)
    forward = [1/a, b/a+1, c, d-Z-k*c]
    inverse = [1/a, (b-1)/a, c, d+Z+k*c]
    # These are product projective automorphisms for every parameter.
    source = s.Matrix([[0, 1, 0], [1, 0, 0], [0, 1, 1]])
    target = s.Matrix([[1, 0, 0], [0, 1, 0], [-Z, -k, 1]])
    base.zero([source.det()+1, target.det()-1])
    base.zero(s.Matrix(forward).subs(dict(zip(base.coords, inverse)),
                                    simultaneous=True)-s.Matrix(base.coords))
    base.zero(-move(concurrent_family(u, -v, Z, 2*k), forward, inverse)-family)
    base.zero(move(family, [c, d, a, b], [c, d, a, b])-symmetric(v, u, -k))
    # A rational cotangent bracket is given explicitly to fix all signs.
    xi, eta = s.symbols('xi eta')
    M = s.Matrix([[a*a+u, a*c+1], [a*c+1, c*c+v]])
    determinant = s.expand(M.det())
    pf = s.expand(family[0, 1]*family[2, 3]
                  -family[0, 2]*family[1, 3]+family[0, 3]*family[1, 2])
    base.zero([determinant-pf,
               determinant-(v*a*a-2*a*c+u*c*c+u*v-1)])
    momenta = M*s.Matrix([xi, eta])
    coordinates = (a, c, xi, eta)
    cotangent = s.zeros(4)
    cotangent[0, 2] = cotangent[1, 3] = 1
    cotangent[2, 0] = cotangent[3, 1] = -1
    cotangent[2, 3], cotangent[3, 2] = k/determinant, -k/determinant
    for i, j, ell in engine.TRIPLES:
        jacobi = sum(
            cotangent[i, h]*s.diff(cotangent[j, ell], coordinates[h])
            +cotangent[j, h]*s.diff(cotangent[ell, i], coordinates[h])
            +cotangent[ell, h]*s.diff(cotangent[i, j], coordinates[h])
            for h in range(4))
        base.zero([s.cancel(jacobi)])
    change = s.Matrix([a, momenta[0], c, momenta[1]])
    differential = change.jacobian(coordinates)
    base.zero([differential.det()+determinant])
    pushed = differential*cotangent*differential.T
    wanted = family.subs({b: momenta[0], d: momenta[1]}, simultaneous=True)
    base.zero((pushed-wanted).applyfunc(s.cancel))
    print('All-parameter symmetric normal form, direct exchange, Pfaffian, '
          'and exact twisted cotangent pushforward: PASS', flush=True)


def certificates(show=False):
    e = s.symbols('e')
    pi = concurrent_family(e, 1, 0, 1)
    pt = regular.dictionary(pi.subs(e, 2))
    J = s.Matrix(engine.derivative_matrix(pt))
    G = s.Matrix(engine.parameter_matrix(pt, []))
    GS = s.Matrix(engine.parameter_matrix(pt, [pt]))
    D = s.Matrix(engine.parameter_matrix(pt, [pt, regular.dictionary(pi.diff(e))]))
    mixed = s.Matrix(8, 8, engine.coordinates(pt)[10:74])
    base.zero(J*D)
    for name, matrix, expected_rank, expected_minor in [
            ('J', J, 67, 60), ('G', G, 15, 85),
            ('G+scale', GS, 16, 96), ('D', D, 17, 12),
            ('mixed', mixed, 4, 1)]:
        assert exact_rank(matrix) == expected_rank
        data = integer_columns(matrix)
        rank, rows, columns, minor = engine.rank_certificate(data)
        assert rank == expected_rank and minor == expected_minor
        assert engine.det_mod([[data[i][j] for j in columns] for i in rows]) == minor
        print(f'{name}: exact QQ rank {rank}, nonzero minor mod 101 = {minor}: PASS')
        if show:
            print('  rows', rows)
            print('  columns', columns)


def exchange():
    e, F, W = s.symbols('e F W')
    pi = concurrent_family(e, F, 0, W)
    forward = [1/c, (d-1)/c, 1/a, (b+a)/a]
    # This is an involution, consisting of factor exchange and two PGL maps.
    base.zero(s.Matrix(forward).subs(dict(zip(base.coords, forward)),
                                    simultaneous=True)-s.Matrix(base.coords))
    transformed = move(pi, forward, forward)
    base.zero(transformed-concurrent_family(-F, -e, 0, -W))
    print('Square-root-free involutive factor exchange, all e/F/W values: PASS')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    args = parser.parse_args()
    point = b_extra_universal_family()
    b_extra_local_double(point, args.certificates)
    universal_and_membership()
    symmetric_coordinates_and_cotangent()
    certificates(args.certificates)
    exchange()


if __name__ == '__main__':
    main()
