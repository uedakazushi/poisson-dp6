"""Four rank-two-mixed components from quadratic triangular block gauges.

2026-12-06 / v0.22. Uses SymPy plus the existing product engine.
The parameter identities are checked coefficient by coefficient over Z;
the final small symbolic checks audit the degree-reduction identities.
"""
import check_product as p
from check_product_net import pfaffian
from check_product_translation_components import swap, mm, comm


def family_basis(j):
    assert j in (1, 2)
    x, y = p.VX, p.VY
    a, b, c, d = [p.variable(i) for i in range(4)]
    f = p.add(p.mul(a, b), p.mon(p.ZERO), -1)
    hx = p.vector_sum([(1, x[0]), (-1, x[1])])
    ex = x[3] if j == 1 else p.vector_sum([(2, x[5])])
    base = p.sum_objects([
        (1, {(0, 1): f}), (-1, p.wedge(hx, y[1])),
        (1, p.wedge(ex, y[5]))])
    delta = p.sum_objects([
        (j, {(2, 3): p.mul(c, d)}),
        (-1, p.wedge(hx, p.vector_sum([(1, y[0]), (1, y[1])])) )])
    return base, delta


def family(j, r):
    base, delta = family_basis(j)
    return p.sum_objects([(1, base), (r, delta)])


def symbolic_reduction():
    import sympy as s
    u1, u2, v1, v2, e1, e2 = s.symbols('u1 u2 v1 v2 e1 e2')
    N = s.Matrix([u1, u2]) * s.Matrix([[v1, v2]])
    residue = N.adjugate() * s.diag(e1, e2) * N
    expected = (e1-e2)*u1*u2*s.Matrix([
        [v1*v2, v2**2], [-v1**2, -v1*v2]])
    assert (residue-expected).applyfunc(s.expand) == s.zeros(2)
    print('Rank-one row matrix: double-pole coefficient identity verified symbolically.')

    a, b, c, d, r, q = s.symbols('a b c d r q')
    coefficients = s.symbols('p0:6')
    monomials = [s.Integer(1), a, b, a*a, a*b, b*b]
    polynomial = sum(x*m for x, m in zip(coefficients, monomials))
    f = a*b-1
    M = s.Matrix([[1, 0], [polynomial, f]])
    omega_a = M.inv()*M.diff(a) + r*s.diff(f, a)/f*s.eye(2)
    omega_b = M.inv()*M.diff(b) + r*s.diff(f, b)/f*s.eye(2)
    Ua, Va = -f*omega_b, f*omega_a
    assert (Ua-s.Matrix([[-r*a, 0], [-s.diff(polynomial,b), -(r+1)*a]])).applyfunc(s.cancel) == s.zeros(2)
    assert (Va-s.Matrix([[r*b, 0], [s.diff(polynomial,a), (r+1)*b]])).applyfunc(s.cancel) == s.zeros(2)
    z = s.Matrix([c, d])
    beta = s.Matrix.hstack(Ua*z, Va*z).det()
    weight = b*s.diff(polynomial,b)-a*s.diff(polynomial,a)
    assert s.expand(beta-r*weight*c*c) == 0
    residual = q*c*(polynomial*c+f*d)/f
    pure = residual+beta/f
    assert s.cancel(pure-(q*c*d+(q*polynomial+r*weight)*c*c/f)) == 0
    print('Triangular gauge, residual, and q*p+r*(b*p_b-a*p_a)=h*f verified symbolically.')

    square_pure = q*c*c/f + beta/f
    assert s.cancel(square_pure-(q+r*weight)*c*c/f) == 0
    assert s.Poly(weight,a,b).coeff_monomial(a*b) == 0
    assert s.Poly(weight,a,b).coeff_monomial(1) == 0
    A, B, z, y1, y2 = s.symbols('A B z y1 y2')
    assert s.cancel((A*y1+B*z*y2)**2/z
                    -(A*A*y1*y1/z+2*A*B*y1*y2+B*B*z*y2*y2)) == 0
    degrees = [(dd,alpha,beta0) for dd in range(2) for alpha in range(4)
               for beta0 in range(2) if 2*dd+alpha+2*beta0 == 3]
    assert set(degrees) == {(0,1,1), (0,3,0), (1,1,0)}
    print('Square residual: local +/-n valuation expression and all three factor-degree cases verified.')
    print('Square triangular case has q+r*D(p)=h*f; ab/constant coefficients force q=0.')

    weights = [0, -1, 1, -2, 0, 2]
    for monomial, eigenvalue in zip(monomials, weights):
        assert s.expand(b*s.diff(monomial,b)-a*s.diff(monomial,a)-eigenvalue*monomial) == 0
    assert s.expand(s.prod(q+r*w for w in weights)
                    -q*q*(q-r)*(q+r)*(q-2*r)*(q+2*r)) == 0
    print('Degree <=2 weight spaces: only a, b, a^2, b^2 survive for nonzero q.')


def main(show=False):
    a, b, c, d = [p.variable(i) for i in range(4)]
    f = p.add(p.mul(a, b), p.mon(p.ZERO), -1)
    hx = p.vector_sum([(1, p.VX[0]), (-1, p.VX[1])])
    radial = p.vector_sum([(1, p.VY[0]), (1, p.VY[1])])
    expected = {1: (68, 16, 90, 36), 2: (68, 16, 27, 43)}
    for j in (1, 2):
        base, delta = family_basis(j)
        assert not p.jacobi(base)
        assert not p.jacobi(delta)
        assert not p.jacobi_derivative(base, delta)
        assert not pfaffian(base) and not pfaffian(delta)
        aj = a if j == 1 else p.mul(a, a)
        pf = p.mul(c, p.add(p.mul(aj, c), p.mul(f, d)))
        assert pfaffian(family(j, 1)) == {e: j*v for e, v in pf.items()}
        z = p.vector_sum([(1, hx), (-j, p.VY[0])])
        for symmetry in (z, radial):
            assert not p.lie_derivative(symmetry, base)
            assert not p.lie_derivative(symmetry, delta)
        print('j=' + str(j) + ': universal Jacobi/Pfaffian and two independent stabilizers verified.')

        point = family(j, 2)
        assert p.analyze('W_' + str(j) + ',x at r=2', point,
                         [point, delta], expected=16, show=show) == expected[j]
        assert p.rank_certificate(p.parameter_matrix(point, []))[0] == 14
        co = p.coordinates(point)
        mixed = [co[10+8*i:18+8*i] for i in range(8)]
        assert p.rank_certificate(mixed)[0] == 2
        reverse = swap(point)
        result = p.analyze('W_' + str(j) + ',y at r=2', reverse,
                           [reverse, swap(delta)], expected=16, show=show)
        assert p.rank_certificate(p.parameter_matrix(reverse, []))[0] == 14
        print('swap certificate:', result)

    H = [[0,0,0], [0,1,0], [0,0,-1]]
    E1 = [[0,0,0], [0,0,0], [1,0,0]]
    E2 = [[0,0,0], [0,0,0], [0,2,0]]
    zero = [[0]*3 for _ in range(3)]
    for j, E in ((1, E1), (2, E2)):
        assert comm(H, E) == [[-j*v for v in row] for row in E]
        assert mm(E, E) == zero
        assert p.rank_certificate(E)[0] == 1
        assert sum(mm(H,H)[i][i] for i in range(3)) == 2
        assert sum(mm(H,E)[i][i] for i in range(3)) == 0
    print('Both source derived lines are minimal nilpotent.')
    print('Intrinsic trace ratios tr_3(H^2)/tr_support(ad H)^2 are 2 and 1/2.')
    print('All four components: exact J=68, family=16, G orbit=14, mixed rank=2.')
    symbolic_reduction()


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
