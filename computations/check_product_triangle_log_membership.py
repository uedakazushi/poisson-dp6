"""All logarithmic triangle-pure structures lie in S union Z_TT union Z_TC.

2026-12-07 / v0.36. Exact QQ identities and complete invariant-cubic kernels.
The geometric classification and closure argument are in the accompanying TeX.
No old checker is executed on import; only the shared global-field model is used.
"""
import sympy as s
import check_product_order_two_pencil_tangent as base

y0, y1, y2, t = s.symbols('y0 y1 y2 t')
yy = s.Matrix([y0, y1, y2])
E = base.E
N = E(0, 1)+E(1, 2)
H = s.diag(1, 1, -2)
D = s.diag(1, 0, -1)
MONS = [y0**i*y1**j*y2**(3-i-j) for i in range(4) for j in range(4-i)]


def zero(values):
    assert all(s.cancel(value) == 0 for value in values)


def action(matrix, polynomial):
    return s.expand(sum((matrix*yy)[i]*s.diff(polynomial, yy[i]) for i in range(3)))


def bracket(a, b):
    return a*b-b*a


def invariant_kernel(matrices, expected):
    equations = []
    for matrix in matrices:
        columns = [s.Poly(action(matrix, m), *yy) for m in MONS]
        equations.extend([[p.coeff_monomial(m) for p in columns] for m in MONS])
    matrix = s.Matrix(equations)
    wanted = s.Matrix([[s.Poly(p, *yy).coeff_monomial(m) for p in expected] for m in MONS])
    zero(matrix*wanted)
    assert wanted.rank() == len(expected)
    assert 10-matrix.rank() == len(expected)


def invariant_spaces():
    pairs = [
        ([D, s.diag(0, 1, -1)], [y0*y1*y2]),
        ([H, E(0, 1)], [y1*y1*y2]),
        ([N, N*N], [y2**3]),
        ([E(0, 1), E(0, 2)], [y1**i*y2**(3-i) for i in range(4)]),
        ([E(1, 0), E(2, 0)], [y0**3]),
    ]
    for matrices, expected in pairs:
        zero(bracket(*matrices))
        invariant_kernel(matrices, expected)
    invariant_kernel([N], [y2**3, y2*(2*y0*y2-y1*y1)])
    invariant_kernel([E(0, 1)], [y1**i*y2**(3-i) for i in range(4)])
    invariant_kernel([H+E(0, 1)], [y1*y1*y2])
    invariant_kernel([s.diag(0, 1, -1)], [y0**3, y0*y1*y2])
    invariant_kernel([H], [y0*y0*y2, y0*y1*y2, y1*y1*y2])
    # All diagonal exceptional weights, with lambda_2=-lambda_0-lambda_1.
    p, q = s.symbols('p q')
    permitted = [p, q, p+q, p-q, 2*p+q, p+2*q]
    for monomial in MONS:
        weight = s.cancel(action(s.diag(p, q, -p-q), monomial)/monomial)
        if weight == 0:
            assert monomial == y0*y1*y2
        else:
            assert any(s.cancel(weight/v).is_Rational for v in permitted)
    print('Five commuting two-planes and all one-generator invariant-cubic cases: PASS', flush=True)


def pair_family(p, q, f, p0, q0, f0):
    zero(bracket(p, q))
    zero([s.trace(p), s.trace(q), action(p, f), action(q, f)])
    zero(p.subs(t, 0)-p0)
    zero(q.subs(t, 0)-q0)
    zero([s.expand(f.subs(t, 0)-f0)])
    # Preserve every ordered pair, not only a chosen basis of its span.
    alpha, beta, gamma, delta = s.symbols('alpha beta gamma delta')
    m0, m1 = alpha*p+beta*q, gamma*p+delta*q
    zero(bracket(m0, m1))
    zero([action(m0, f), action(m1, f)])


def cartan_deformations():
    nt = E(0, 1)+t*s.diag(1, -1, 0)
    ft = (2*t*y0+y1)*y1*y2
    pair_family(H, nt, ft, H, E(0, 1), y1*y1*y2)
    assert s.Matrix([[2*t, 1, 0], [0, 1, 0], [0, 0, 1]]).det() == 2*t
    nt = N+t*D
    qt = nt*nt-s.trace(nt*nt)*s.eye(3)/3
    r = s.Matrix([[2*t*t, 2*t, 1], [0, t, 1], [0, 0, 1]])
    ft = s.prod(r*yy)
    pair_family(nt, qt, ft, N, N*N, y2**3)
    zero(r*nt-s.diag(t, 0, -t)*r)
    assert s.factor(r.det()) == 2*t**3
    h1, h2 = s.diag(1, 0, -1), s.diag(0, 1, -1)
    r = s.Matrix([[t, 1, 0], [0, 0, 1], [0, 1, -1]])
    p = (t*r.inv()*h1*r).applyfunc(s.cancel)
    q = (t*r.inv()*h2*r).applyfunc(s.cancel)
    pp, qq = (2*p-q)/3, (p-2*q)/3
    ft = s.prod(r*yy)
    pair_family(pp, qq, ft, E(0, 1), E(0, 2), y1*y2*(y1-y2))
    assert r.det() == -t
    r = s.Matrix([[1, t, 0], [1, 0, t], [1, -t, -t]])
    p = (t*r.inv()*h1*r).applyfunc(s.cancel)
    q = (t*r.inv()*h2*r).applyfunc(s.cancel)
    ft = s.prod(r*yy)
    pair_family(p, q, ft, E(1, 0), E(2, 0), y0**3)
    assert s.factor(r.det()) == 3*t*t
    print('Four explicit simultaneous Cartan/cubic deformations, all ordered coefficients retained: PASS', flush=True)


def principal_nilpotent_to_secant():
    alpha, beta = s.symbols('alpha beta')
    nt = N+t*D
    ell = y2+t*y1
    q = 2*y0*y2-y1*y1
    conic = alpha*ell*ell+(beta+t)*q
    ft = ell*conic
    zero([action(nt, ell), action(nt, q), action(nt, ft)])
    zero([ft.subs(t, 0)-y2*(alpha*y2*y2+beta*q)])
    determinant = s.factor((s.hessian(conic, yy)/2).det())
    assert determinant == -(beta+t)**2*(alpha*t*t-beta-t)
    zero([conic.subs(y2, -t*y1)+(beta+t)*y1*(2*t*y0+y1)])
    # For every alpha,beta the determinant is not identically zero in t.
    assert s.Poly(alpha*t*t-beta-t, t).coeff_monomial(t) == -1
    print('All regular-nilpotent cubic parameters deform to smooth conic plus secant: PASS', flush=True)


def affine_convention():
    a, b, c, d = base.coords
    matrix = base.matrices[0]
    ff = sum(coef*mon for coef, mon in zip(base.bs, MONS))
    bb = ff.subs({y0: 1, y1: c, y2: d})
    w = matrix*s.Matrix([1, c, d])
    x, y = w[1]-c*w[0], w[2]-d*w[0]
    lie = x*s.diff(bb, c)+y*s.diff(bb, d)-(s.diff(x, c)+s.diff(y, d))*bb
    zero([lie-action(matrix, ff).subs({y0: 1, y1: c, y2: d})])
    print('Homogeneous SL3 invariance equals affine Poisson Lie derivative: PASS', flush=True)


def main():
    affine_convention()
    invariant_spaces()
    cartan_deformations()
    principal_nilpotent_to_secant()
    print('All logarithmic triangle-pure membership identities: PASS')


if __name__ == '__main__':
    main()
