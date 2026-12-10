"""All-parameter I_y membership of the dependent four-parameter zero-center family.

2026-12-10 / v0.67. Python 3 + SymPy; exact polynomial arithmetic.
The compatible global pencil is checked universally, including every zero
and resonant parameter. On epsilon*q1 != 0 an actual factor swap, scalar,
and two projectivities identify it with the existing I_x normal family.
Polynomial extension and closedness give all remaining parameter values.
No scratch input, tangent-space inference, or formal proof is used.
"""
import sympy as s
import check_product_concurrent_zero_center as zero_center
import check_product_doubleline_minimal as minimal

base, engine = zero_center.base, minimal.engine
a, b, c, d = base.coords
q0, q1, h, k, epsilon = s.symbols('q0 q1 h k epsilon')


def family(q0=q0, q1=q1, h=h, k=k):
    return zero_center.matrix([
        a*(a-1), 1, 0, (2*a-1)*c+q0+q1*d, h+k*d, 0])


def direction(q1=q1, k=k):
    return zero_center.matrix([
        -q1*a*a/2, 0, -a, 0, (k-1)*a*c-b, c])


def universal_pencil():
    sigma, delta = family(), direction()
    pencil = sigma+epsilon*delta
    for pi in (sigma, delta, pencil):
        base.zero(base.jacobi(pi))
        zero_center.globality(pi)
    base.zero(pencil.subs(epsilon, 0)-sigma)
    base.zero([pencil[2, 3]-epsilon*c])
    # The homogeneous second pure cubic is epsilon*y0^2*y1.
    y0, y1, y2 = s.symbols('y0 y1 y2')
    homogenized = s.cancel(y0**3*pencil[2, 3].subs(
        {c: y1/y0, d: y2/y0}, simultaneous=True))
    assert homogenized == epsilon*y0*y0*y1
    print('Universal global sigma, delta and compatible pencil; B=epsilon*c: PASS', flush=True)
    return pencil


def actual_identification(pencil):
    # Factor exchange is an involutive automorphism of P2 x P2.
    swapped = zero_center.push(
        pencil, [c, d, a, b], {a: c, b: d, c: a, d: b})
    # These maps are used only on epsilon*q1 != 0.
    forward = [a, b+q0/q1, -epsilon*c, -epsilon*d/q1]
    inverse = {b: b-q0/q1, c: -c/epsilon, d: -q1*d/epsilon}
    transformed = zero_center.push(swapped/epsilon, forward, inverse)
    parameters = {
        minimal.alpha: -1/q1,
        minimal.lam: s.Rational(1, 2)-1/(epsilon*q1),
        minimal.p: 0,
        minimal.q: k/q1,
        minimal.r: h/q1-k*q0/q1**2,
        minimal.sigma: 0,
    }
    expected = minimal.family().subs(parameters, simultaneous=True)
    base.zero(transformed-expected)
    source = s.Matrix([[1, 0, 0], [0, 1, 0], [q0/q1, 0, 1]])
    target = s.diag(1, -epsilon, -epsilon/q1)
    assert source.det() == 1
    assert target.det() == epsilon**2/q1
    print('Actual swap, scalar and projectivities: all six coefficients equal the I_x family: PASS', flush=True)
    print('Only epsilon*q1 is inverted for this identification; the original pencil is polynomial everywhere.', flush=True)


def main():
    actual_identification(universal_pencil())
    print('Dependent four-parameter zero-center family: all points lie in I_y by closedness: PASS')


if __name__ == '__main__':
    main()
