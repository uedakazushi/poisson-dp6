"""2026-12-08 / v0.50: regular-P B main, a 16-dimensional curvilinear triple.

Run with the poisson-dp6 computations directory on PYTHONPATH.
No pickle, fitted series, or cached matrix is used.  Universal first and
second transverse jets are reconstructed over QQ(s), and the nonzero
third obstruction is certified in all 84 variables at s=4.
The certificate flag also displays the universal jets and their pivot data.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_highest_regular_p as rp
from check_product_doubleline_highest_proportional import move
from check_product_doubleline_resonance_zero import rational_coordinates
from check_product_triangle_zero_pure_components import integer_columns

base, g, regular, engine = rp.base, rp.g, rp.regular, rp.engine
a, b, c, d = base.coords
sigma = s.symbols('sigma')


def canonical(S, Z=0, W=1):
    return g.six([a, 0, a*(a+S*c), a-S*c,
                  Z+W*c+(S-2)*d+a*(b+c)-2*S*(S-1)*b*c, S*S*c*c])


def exact_rank(M):
    return DomainMatrix.from_Matrix(s.Matrix(M)).convert_to(s.QQ).rank()


def coefficients_to_object(vec):
    return engine.sum_objects(zip(vec, engine.BASIS))


def full_main_and_normalization():
    y, r, z, w, q = s.symbols('y r z w q')
    x = ((sigma-2)*y+(sigma-1)*r)/2
    full = rp.bivector(rp.model(0, sigma*sigma, y, -x*(y+r)/2,
                                sigma-2, x, z, w, 0, r, -2*sigma*(sigma-1)))
    rp.same_span(base.coeffs(base.jacobi(full), base.coords),
                 [(sigma-2)*((sigma-1)*y+sigma*r)])
    # Main component of this closed-point table: q=y+r, y=sigma*q.
    main = full.subs({y: sigma*q, r: (1-sigma)*q}, simultaneous=True)
    expected = rp.bivector(rp.model(0, sigma*sigma, sigma*q, q*q/4,
        sigma-2, -q/2, z, w, 0, (1-sigma)*q, -2*sigma*(sigma-1)))
    base.zero(main-expected)
    base.zero(base.jacobi(main))
    g.globality(main, (sigma, q, z, w))
    base.zero(base.jacobi(full.subs(sigma, 2)))

    theta = q/(2*sigma)
    Z = z-w*theta+(sigma-2)*theta*theta/2
    W = w-2*(sigma-1)*theta
    shifted = move(main, [a, b, c+theta, d+theta*c+theta*theta/2],
                   [a, b, c-theta, d-theta*c+theta*theta/2])
    base.zero([s.factor(F) for F in shifted-canonical(sigma, Z, W)])
    shifted = move(shifted, [a, b, c, d+Z/(sigma-2)],
                    [a, b, c, d-Z/(sigma-2)])
    normalized = W*move(shifted, [a/W, b/W, c/W, d/(W*W)],
                          [a*W, b*W, c*W, d*W*W])
    base.zero([s.factor(F) for F in normalized-canonical(sigma)])
    # A legal product affine transformation directly identifies W=0 and
    # W=1 for sigma != 1, without changing sigma or the constant Z.
    h = s.symbols('h')
    sheared = move(canonical(sigma, z, w), [a, b+h, c, d+h*c],
                   [a, b-h, c, d-h*c])
    base.zero([s.factor(F) for F in
               sheared-canonical(sigma, z, w+2*(sigma-1)**2*h)])
    pi = canonical(sigma)
    base.zero(base.jacobi(pi))
    g.globality(pi, (sigma,))
    pf = pi[0, 1]*pi[2, 3]+pi[0, 3]*pi[1, 2]
    base.zero([pf-a**3])
    print('Full B table: two irreducible closed-point parts, main family and generic normalization, global Jacobi and Pf=a^3: PASS', flush=True)
    print('Product affine shear: W -> W+2(sigma-1)^2 h in all six coefficients; W=0 and W=1 sweeps have the same closure: PASS', flush=True)


def field_solution(A, rhs):
    reduced, pivots = DomainMatrix.from_Matrix(A.row_join(rhs)).to_field().rref()
    assert pivots == tuple(range(A.cols))
    return reduced.to_Matrix()[:, A.cols]


def universal_sections(show=False):
    pi = canonical(sigma)
    point = regular.dictionary(pi)
    J = s.Matrix(engine.derivative_matrix(point))
    D = s.Matrix(engine.parameter_matrix(point, [point, regular.dictionary(pi.diff(sigma))]))
    assert DomainMatrix.from_Matrix(J).to_field().rank() == 67
    assert DomainMatrix.from_Matrix(D).to_field().rank() == 16
    mixed = J[:, 10:74]
    columns = mixed.subs(sigma, 4).rref()[1]
    selected = mixed[:, list(columns)]
    rows = selected.subs(sigma, 4).T.rref()[1]
    free = 71-10
    assert len(columns) == len(rows) == 57 and free not in columns
    mixed_columns, mixed_rows = tuple(10+i for i in columns), tuple(rows)
    solution = field_solution(selected.extract(rows, range(57)),
                              -mixed.extract(rows, [free]))
    delta = s.zeros(84, 1)
    delta[71] = 1
    for i, column in enumerate(columns):
        delta[10+column] = s.factor(solution[i])
    denominator = s.lcm([s.denom(F) for F in delta])
    delta = (denominator*delta).applyfunc(s.factor)
    divisor = s.gcd_list([F for F in delta if F != 0])
    delta = (delta/divisor).applyfunc(s.factor)
    base.zero((J*delta).applyfunc(s.cancel))

    q2 = rational_coordinates(engine.jacobi(coefficients_to_object(delta)))
    columns = J.subs(sigma, 4).rref()[1]
    selected = J[:, list(columns)]
    rows = selected.subs(sigma, 4).T.rref()[1]
    assert len(columns) == len(rows) == 67
    solution = field_solution(selected.extract(rows, range(67)), -q2.extract(rows, [0]))
    eta = s.zeros(84, 1)
    for i, column in enumerate(columns):
        eta[column] = s.factor(solution[i])
    base.zero((J*eta+q2).applyfunc(s.factor))
    if show:
        print('Universal delta pivot columns (full basis):', mixed_columns, flush=True)
        print('Universal delta pivot rows:', mixed_rows, flush=True)
        print('Universal eta pivot columns:', tuple(columns), flush=True)
        print('Universal eta pivot rows:', tuple(rows), flush=True)
        print('Universal delta:', {i: F for i, F in enumerate(delta) if F != 0}, flush=True)
        print('Universal eta:', {i: F for i, F in enumerate(eta) if F != 0}, flush=True)
    print('Universal QQ(sigma) kernel and second transverse jet: J delta=0, J eta+Jac(delta)=0 in all 160 equations: PASS', flush=True)
    return J, D, delta, eta


def third_order_certificate(data, show=False):
    J, D, delta, eta = data
    J0, D0 = J.subs(sigma, 4), D.subs(sigma, 4)
    scale = delta[71].subs(sigma, 4)
    assert scale != 0
    delta0 = delta.subs(sigma, 4)/scale
    eta0 = eta.subs(sigma, 4)/(scale*scale)
    base.zero(J0*D0)
    base.zero(J0*delta0)
    q2 = rational_coordinates(engine.jacobi(coefficients_to_object(delta0)))
    base.zero(J0*eta0+q2)
    q3 = rational_coordinates(engine.jacobi_derivative(
        coefficients_to_object(delta0), coefficients_to_object(eta0)))
    mixed = s.Matrix(8, 8, engine.coordinates(regular.dictionary(canonical(4)))[10:74])
    assert exact_rank(mixed) == 4
    for name, M, rank, determinant in (
            ('J', J0, 67, 14), ('D', D0, 16, 80),
            ('[D|delta]', D0.row_join(delta0), 17, 14),
            ('[J|q3]', J0.row_join(q3), 68, 88)):
        assert exact_rank(M) == rank
        values = integer_columns(M)
        certificate = engine.rank_certificate(values)
        assert certificate[0] == rank and certificate[3] == determinant
        rowids, colids = certificate[1:3]
        assert engine.det_mod([[values[i][j] for j in colids] for i in rowids]) == determinant
        print(f'{name}: exact QQ rank {rank}; nonzero minor mod101={determinant}: PASS', flush=True)
        if show:
            print(name, certificate, flush=True)
    # All freedom in the quadratic correction leaves the cubic cokernel class
    # unchanged. This is also implied by the relative two-jet argument.
    cross = []
    for k in J0.nullspace():
        cross.append(rational_coordinates(engine.jacobi_derivative(
            coefficients_to_object(delta0), coefficients_to_object(k))))
    assert len(cross) == 17
    assert exact_rank(J0.row_join(s.Matrix.hstack(*cross))) == 67
    print('All 17 kernel changes of the second correction preserve the nonzero cubic obstruction class: PASS', flush=True)


def exchange_identity():
    tau = (2-sigma)/(sigma*sigma)
    forward = [tau/c, (d+1)/c, (sigma-2)/a, (sigma-2)*b/a]
    inverse = [(sigma-2)/c, d/c, tau/a, tau*b/a-1]
    moved = -move(canonical(sigma), forward, inverse)/(sigma*sigma)
    base.zero([s.factor(F) for F in moved-canonical(1/sigma, -tau, 1/(sigma*sigma))])
    print('Factor exchange plus legal product projective transformations: exact all-six-coefficient sigma -> 1/sigma identity: PASS', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    args = parser.parse_args()
    full_main_and_normalization()
    data = universal_sections(args.certificates)
    third_order_certificate(data, args.certificates)
    exchange_identity()
    print('Regular-P B main component: complete main-family membership and a general curvilinear triple of dimension 16: PASS', flush=True)


if __name__ == '__main__':
    main()
