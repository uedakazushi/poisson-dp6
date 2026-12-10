"""Full concurrent common-image square-zero chart, including closed loci.

2026-12-10 / v0.65. Python 3 + SymPy. No generated inputs are used.
Run with the project's computations directory on PYTHONPATH when this file
is outside that directory. The reduction uses all 64 mixed and ten target
pure coefficients before R=E01,L=E02. Boundary nilpotence is used only as a
closed-point consequence; no assertion about a nonreduced quotient is made.
"""
import sympy as s
import check_product_order_two_pencil_tangent as base
import check_product_doubleline_regular as regular
import check_product_doubleline_kernel_completion as known

a, b, c, d = base.coords
x = base.xs
engine = regular.engine
u, v, w = s.symbols('u v w')


def pi_matrix(U, V, B):
    pi = base.bivector(U, V, B)
    pi[0, 1], pi[1, 0] = a*(a-1), -a*(a-1)
    return pi


def full_chart():
    rule = {}
    for index, M in [(4, base.E(0, 1)), (7, base.E(0, 2))]:
        rule.update(s.solve(list(base.matrices[index]-M), x[8*index:8*index+8]))
    U, V = base.U.subs(rule), base.V.subs(rule)
    equations = base.coeffs(base.jacobi(pi_matrix(U, V, base.B)), base.coords)
    RU, RV, RB, free, residual = regular.row_reduce(U, V, base.B, equations)
    assert len(equations) == 180 and len(free) == 32 and len(residual) == 76
    assert RU[1, 0] == RU[2, 0] == 0
    assert s.diff(RU[0, 0], b) == 0 and s.degree(RU[0, 0], a) <= 2
    # Each of P, P+D+K, K is nilpotent. The first column above implies
    # that the three corresponding values of U00 vanish; hence U00=0.
    zero_equations = base.coeffs([U[0, 0]])
    zero_rule = dict(zip(x, next(iter(s.linsolve(zero_equations, x)))))
    U, V = U.subs(zero_rule, simultaneous=True), V.subs(zero_rule, simultaneous=True)
    equations = base.coeffs(base.jacobi(pi_matrix(U, V, base.B)), base.coords)
    for N in [U.subs({a: 0, b: 0}), U.subs({a: 1, b: 0}), U.diff(a, 2)/2]:
        equations.append(s.trace(N*N))
    reduced = regular.row_reduce(U, V, base.B, equations)
    assert len(equations) == 183 and len(reduced[3]) == 29 and len(reduced[4]) == 73
    reduced = regular.polynomial_eliminate(*reduced)
    U, V, B, free, equations = reduced
    assert len(free) == 19 and len(equations) == 63
    r, z = x[8], x[22]-x[7]
    hh = r+2*z*r*r
    expected = s.Matrix([
        [0, -a*a*x[54]-a*x[6]+b-x[22], -a*a*x[55]+a*b-a*x[7]-x[23]],
        [0, a*a*x[45]*hh+a*z*r*r-x[28]*r, a*a*hh-2*a*x[28]*r],
        [0, -2*a*x[45]*hh+r, -a*a*x[45]*hh-a*z*r*r+x[28]*r]])
    base.zero(U-expected)
    base.zero([V[1, 0]-a*r*r, V[2, 0]+r*r])
    P, T, K = U.subs({a: 0, b: 0}), U.subs({a: 1, b: 0}), U.diff(a, 2)/2
    pp, kk = x[28]*r, x[45]*hh
    base.zero([s.trace(P*P)/2-pp*pp, s.trace(K*K)/2-kk*kk])
    correction = kk*kk+2*kk*(z*r*r+pp-hh)+pp*pp-2*pp*(z*r*r+r)
    base.zero([s.trace(T*T)/2-r*r*(1+z*r)**2-correction])
    # A short retained Jacobi equation, useful as a written certificate:
    # once pp=kk=0 it is (zr+1)(4zr-3)=0, excluding r=0.
    certificate = ((4*x[23]-6*base.bs[3])*kk
                   +2*pp*(3*base.bs[8]+x[6]-x[55])
                   +4*z*z*r*r+z*r-3)
    assert s.expand(certificate/3) in equations
    # Consequently pp=kk=0, then r(1+zr)=0 at every complex closed point.
    assert x[23]*r*r in equations and x[54]*r*r in equations
    assert -s.S.One in [s.expand(e.subs(r, 0)) for e in equations]
    print('All coefficients: invariant image line; 29/73 -> 19/63; boundary nilpotence split: PASS', flush=True)
    return U, V, B, free, equations


def normal_family():
    U = s.Matrix([[0, b, a*a+a*b-a], [0, -a, -a*a], [0, 1, a]])
    V = s.Matrix([
        [(-2*a*v-2*a-3*b-2*u+1)/3, -a*v-b*v-b+v-w, a*b-a*w+b*b+b*u-b],
        [a, (a*v+a+u+1)/3, -a*b],
        [-1, -1, (a*v+a+3*b+u-2)/3]])
    return U, V, c*d*(c+d)


def normalization_and_exhaustion(data):
    U, V, B, free, equations = data
    ss, tt = s.symbols('ss tt')
    lam = s.symbols('lam', nonzero=True)
    # Actual source projectivity b'=b+ss+tt*a, determinant one.
    moved_U = U.subs(b, b-ss-tt*a).applyfunc(s.expand)
    moved_V = (V+tt*U).subs(b, b-ss-tt*a).applyfunc(s.expand)
    assert moved_U[0, 1].coeff(a, 0).coeff(b, 0) == -x[22]-ss
    assert moved_U[0, 1].coeff(a, 1) == -x[6]-tt
    assert moved_U[0, 2].coeff(a, 1).coeff(b, 0) == -x[7]-ss
    assert moved_U[2, 1].subs({a: 0, b: 0}) == x[8]
    assert moved_U.diff(b) == base.E(0, 1)+a*base.E(0, 2)
    # b'=lam*b, (c',d')=(c/lam^2,d/lam^2), then total scale 1/lam.
    # Mixed matrices transform as U'=T U(a,b/lam)T^-1/lam,
    # V'=T V(a,b/lam)T^-1. Both are genuine constant projectivities.
    target = s.diag(1, lam**-2, lam**-2)
    scaled_U = (target*U.subs(b, b/lam)*target.inv()/lam).applyfunc(s.cancel)
    assert scaled_U.diff(b) == base.E(0, 1)+a*base.E(0, 2)
    assert scaled_U[2, 1].subs({a: 0, b: 0}) == x[8]/lam
    assert scaled_U[0, 2].coeff(a, 1).coeff(b, 0) == -lam*x[7]
    # The r=0 branch is already empty without source normalization.
    # The source translation/shear then sets m22=m6=0 on r!=0.
    zero_rule = {x[8]: 0, x[22]: 0, x[6]: 0}
    zero_equations = [s.expand(e.subs(zero_rule)) for e in equations]
    assert -s.S.One in zero_equations
    # For r!=0, choose lam=r. Then r=1 and z=-1. Nilpotence gives
    # m28=m45=0; Jacobi gives m23=m54=0. No omitted denominator locus.
    rule = {x[8]: 1, x[22]: 0, x[6]: 0, x[7]: 1}
    rule.update({x[i]: 0 for i in [23, 28, 45, 54]})
    NU, NV, NB, nf, ne = regular.row_reduce(
        U.subs(rule, simultaneous=True), V.subs(rule, simultaneous=True),
        B.subs(rule, simultaneous=True),
        [s.expand(e.subs(rule, simultaneous=True)) for e in equations])
    assert nf == [x[24], x[46], x[47]] and ne == []
    expected_U, expected_V, expected_B = normal_family()
    parameters = {x[24]: u, x[46]: v, x[47]: w}
    base.zero(NU.subs(parameters)-expected_U)
    base.zero(NV.subs(parameters)-expected_V)
    base.zero([NB-expected_B])
    pi = pi_matrix(expected_U, expected_V, expected_B)
    base.zero(base.jacobi(pi))
    known.global_coefficients(pi, (u, v, w))
    print('Lawful projectivities and scaling; empty r=0; complete affine three-family with full B: PASS', flush=True)
    return pi


def concurrent_component_membership(pi):
    h, q = known.h, known.q
    values = [1-a*a, -(a+c)**2, -(a+c)*(b+d)-a*c-1,
              -(a+c)*(b+d)+a*c+1,
              -(b+d)**2+h*(a*d-b*c)+h+1+q*(b+d-c), 1-c*c]
    old = s.zeros(4)
    for ij, value in zip(engine.PAIRS, values):
        old[ij], old[ij[::-1]] = value, -value
    # This is equation (product-concurrent-eighteen-symmetric), already
    # proved to lie in C_conc. The following is one product projectivity.
    phi = s.Matrix([(a+1)/2, -(a+b)/2, (c-1)/d, 2/d])
    inverse = {a: 2*a-1, b: 1-2*a-2*b, c: 1+2*c/d, d: 2/d}
    derivative = phi.jacobian(base.coords)
    moved = (derivative*old*derivative.T).subs(inverse, simultaneous=True).applyfunc(s.cancel)
    parameters = {u: (q-h)/2, v: h, w: (h-q)/2}
    base.zero(moved-pi.subs(parameters, simultaneous=True))
    sample = pi.subs({u: -s.Rational(3, 2), v: 3, w: s.Rational(3, 2)})
    minor = regular.rank_certificate(sample, 66)
    # C_conc has dimension18. Tangent dimension84-66=18 gives a unique
    # component through this point. The entire A^3-image is irreducible,
    # so its closure lies in C_conc, including every exceptional parameter.
    print(f'Exact C_conc slice with all six coefficients; full J rank66/minor{minor}: PASS', flush=True)


def main():
    pi = normalization_and_exhaustion(full_chart())
    concurrent_component_membership(pi)
    print('Every concurrent common-image independent square-zero closed point lies in C_conc: PASS', flush=True)


if __name__ == '__main__':
    main()
