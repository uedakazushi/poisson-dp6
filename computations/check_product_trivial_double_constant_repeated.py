"""Trivial monodromy with a constant repeated horizontal row.

2026-12-07 / v0.32. Exact full affine coefficient systems, all integer
resonances, and polynomial memberships in Z_CT, W_1,x and A_MM.
The local logarithmic reduction and integer case analysis are proved in
the corresponding section; no finite sample of exponents proves them.
"""
import itertools
import sympy as s
import check_product_order_two_pencil_tangent as base

a, b, c, d = base.coords
coords = (a, b, c, d)
secant, tangent = a*b-1, b-a*a


def zero(values):
    assert all(s.cancel(value) == 0 for value in values)


def coefficients(values, variables=coords):
    return [co for value in values
            for co in s.Poly(s.expand(value), *variables).coeffs()]


def ideal_equal(left, right, variables):
    assert s.groebner(left, *variables, domain=s.QQ) == s.groebner(right, *variables, domain=s.QQ)


def pair(x):
    return (x[2]+a*x[0]+b*x[4]+a*a*x[6]+a*b*x[7],
            x[3]+b*x[1]+a*x[5]+a*b*x[6]+b*b*x[7])


def biv(f, u, v, B):
    out = s.zeros(4)
    for ij, value in zip(itertools.combinations(range(4), 2), (f, *u, *v, B)):
        out[ij], out[ij[::-1]] = value, -value
    return out


def pf(pi):
    return s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])


def globality(pi):
    unknown = s.symbols('global0:8')
    up, vp = pair(unknown)
    for target in (2, 3):
        for mon in (1, c, d):
            u = s.Poly(pi[0, target], c, d).coeff_monomial(mon)
            v = s.Poly(pi[1, target], c, d).coeff_monomial(mon)
            eq = coefficients([u-up, v-vp], (a, b))
            assert s.linsolve(eq, unknown) != s.EmptySet


def push(pi, forward, inverse, scale=1):
    differential = s.Matrix(forward).jacobian(coords)
    return (scale*differential*pi*differential.T).subs(
        dict(zip(coords, inverse)), simultaneous=True).applyfunc(s.cancel)


def local_and_flat_systems():
    rho, z1, z2 = s.symbols('rho z1 z2')
    P, Q = s.diag(rho+1, rho), s.Matrix([[0, 1], [0, 0]])
    zz = s.Matrix([z1, z2])
    zero(P*Q-Q*P-Q)
    assert s.det(s.Matrix.hstack(P*zz, Q*zz)) == -rho*z2*z2
    yy = s.Matrix(s.symbols('y0:3'))
    q20, q21 = s.symbols('q20 q21')
    Qthree = s.Matrix([[0, 0, 0], [0, 0, 0], [q20, q21, 0]])
    assert s.det(s.Matrix.hstack(yy, s.diag(0, 0, 1)*yy, Qthree*yy)) == 0

    r = s.symbols('r')
    x = s.symbols('x0:8')
    u, v = pair(x)
    for f in (secant, tangent):
        flat = f*(s.diff(u, a)+s.diff(v, b))-(1-r)*(s.diff(f, a)*u+s.diff(f, b)*v)
        if f == secant:
            expected = [x[0]+x[1], (2*r+1)*x[6], (2*r+1)*x[7],
                        (r-1)*x[4], (r-1)*x[5],
                        (r-1)*x[2]-3*x[7], (r-1)*x[3]-3*x[6]]
        else:
            expected = [x[7], (2*r+1)*x[6], 2*(1-r)*x[4]+(r+2)*x[6],
                        x[0]+r*x[1], (2*r+1)*(r-1)*x[1],
                        (1-r)*(2*x[2]-x[5]), (r-1)*x[3]]
        ideal_equal(coefficients([flat], (a, b)), expected, list(x)+[r])
        # lambda=1 is kept, not discarded as a generic-residue exception.
        sol = next(iter(s.linsolve(coefficients([flat.subs(r, 1)], (a, b)), x)))
        assert sol[0]+sol[1] == 0 and sol[6] == sol[7] == 0
        assert len(set().union(*(e.free_symbols for e in sol))) == 5
    # The five translations at residue one are all derivatives of quadratics.
    h = s.symbols('h0:6')
    potential = sum(co*mon for co, mon in zip(h, (1, a, b, a*a, a*b, b*b)))
    u, v = -s.diff(potential, b), s.diff(potential, a)
    zero([s.diff(u, a)+s.diff(v, b)])
    print('Local nonlogarithmic obstruction and full eight-coefficient flatness at every residue: PASS')


def all_affine_jacobi():
    r, inv = s.symbols('r inverse_r')
    p, q, w, z, t = s.symbols('p q w z t')
    h0, h1, h2 = s.symbols('h0 h1 h2')
    B = h0+h1*c+h2*d
    for f in (secant, tangent):
        if f == secant:
            pi = biv(f, (-r*a*c, -a*d+p+q*b), (r*b*c, b*d+w+z*a), B)
            parameters = [p, q, w, z, h0, h1, h2, r, inv]
            expected = [p, q, w, z, h1, h2, (r+1)*h0, r*inv-1]
            expected_zero = [h0, h1, h2*p, h2*q, h2*w, h2*z]
        else:
            pi = biv(f, (-r*c, -d+t*a+p+q*b), (-2*r*a*c, -2*a*d-t*b+w+z*a), B)
            parameters = [p, q, w, z, t, h0, h1, h2, r, inv]
            expected = [q, t, h1, h2, z-2*p, (r+1)*h0, r*inv-1]
            expected_zero = [h1, h0+h2*p, h2*q, h2*t, h2*w, h2*(z-2*p)]
        J = base.jacobi(pi)
        zero(J[:2])
        eq = coefficients(J[2:])
        ideal_equal(eq+[r*inv-1], expected, parameters)
        ideal_equal([v.subs(r, 0) for v in eq], expected_zero,
                    [v for v in parameters if v not in (r, inv)])
    print('Every affine Jacobi coefficient: secant exclusion, tangent integer family, and r=0 stratum: PASS')


def tangent_normal(r, w, h):
    return biv(tangent, (-r*c, -d), (-2*r*a*c, -2*a*d+w), h)


def normal_forms_and_memberships():
    r, w, h, t, n, kappa, eps, delta = s.symbols('r w h t n kappa eps delta')
    pi = tangent_normal(r, w, h)
    zero([j-wanted for j, wanted in zip(base.jacobi(pi), (0, 0, (r+1)*h, 2*a*(r+1)*h))])
    zero([pf(pi)-h*tangent-r*w*c])
    globality(pi)

    # Rational horizontal coordinates for every integer exponent.
    exponent = s.symbols('exponent', integer=True)
    N = s.Matrix([[1, 0, 0], [0, tangent**exponent, 0], [w*a, 0, tangent]])
    affine_a = s.Matrix([[0, 0, 0], [0, -2*exponent*a, 0], [w, 0, -2*a]])/tangent
    affine_b = s.Matrix([[0, 0, 0], [0, exponent, 0], [0, 0, 1]])/tangent
    zero(N.diff(a)-N*affine_a)
    zero(N.diff(b)-N*affine_b)
    # Translation w da/f has a nonzero tangential coefficient on C.
    assert affine_a[2, 0]*tangent == w

    # Logarithmic families and simultaneous SNC deformations.
    for f in (secant, b+delta*b*b-a*a):
        logpi = biv(f, (-n*s.diff(f, b)*c, 0), (n*s.diff(f, a)*c, 0), c*(kappa+eps*d))
        zero(base.jacobi(logpi)); globality(logpi)

    # Every integer W branch is handled by an actual polynomial family.
    R = -r
    changed = push(tangent_normal(r, w, 0), (a, b, 1/c, d/c), (a, b, 1/c, d/c))
    standard = biv(tangent, (-R*c, -(R+1)*d), (-2*R*a*c, -2*(R+1)*a*d+w*c), 0)
    zero(changed-standard)
    ft = b+t*t*b*b-a*a
    H = 1+2*t*t*b
    deformation = biv(ft, (-R*H*c, -(R+1)*H*d-w*t*c),
                      (-2*R*a*c, -2*(R+1)*a*d+w*c), 2*R*t*c*d)
    zero(base.jacobi(deformation)); globality(deformation)
    zero(deformation.subs(t, 0)-standard)
    forward = (1+2*t*(a+t*b), 1+2*t*(-a+t*b), c, d/(2*w*t))
    inverse = ((a-b)/(4*t), (a+b-2)/(4*t*t), c, 2*w*t*d)
    eta = biv(secant, (-R*a*c, -(R+1)*a*d), (R*b*c, (R+1)*b*d+c), R*c*d)
    zero(push(deformation, forward, inverse, 1/(2*t))-eta)
    print('All integer W_1 branches: rational frames, universal Poisson deformation, and six-coefficient identification: PASS')

    # The exceptional r=-1 constant pure coefficient belongs to A_MM.
    gt = (1+t*a)*b-a*a
    exceptional = biv(gt, ((1+t*a)*c, -(1+t*a)*d),
                      ((2*a-t*b)*c, -(2*a-t*b)*d+w), h-t*c*d)
    zero(base.jacobi(exceptional)); globality(exceptional)
    zero(exceptional.subs(t, 0)-tangent_normal(-1, w, h))
    mu = biv(secant, (a*c, -a*d-w*t), (-b*c, b*d), c*d-h/t)
    forward = (1-t*a+t*t*b, 1+t*a, c, d)
    inverse = ((b-1)/t, (a+b-2)/(t*t), c, d)
    zero(push(exceptional, forward, inverse, -1/t)-mu)
    print('Exceptional r=-1, all h,w: universal A_MM deformation and all six coefficients: PASS')


def main():
    local_and_flat_systems()
    all_affine_jacobi()
    normal_forms_and_memberships()
    print('PASS: all constant repeated rows with trivial projective monodromy are exhausted.')


if __name__ == '__main__':
    main()
