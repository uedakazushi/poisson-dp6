"""Minimal nonzero K, L=0 and P proportional to K: the entire slice.

2026-12-08 / v0.47. Python 3 + SymPy; exact rational arithmetic.
All eight coefficients of each projective field and all ten pure cubic
coefficients are retained before linear reduction.  The normalized
residual ideal and actual global Poisson deformations are checked.
This does not classify P outside the span of K or a full local ring.
The final check records an explicit nonproportional-P input for further
research; its nonzero t and z branches are not assigned to components.
"""
import sympy as s
import check_product_doubleline_log_general as g

base, regular = g.base, g.regular
a, b, c, d = base.coords
K = base.E(2, 0)
C0 = g.projective(q2=-2)


def transformations():
    """Normalize P=pK and then the entire affine C fiber."""
    D, _ = g.generic('d')
    C, _ = g.generic('c')
    H, _ = g.generic('h')
    p = s.symbols('p')
    pi = regular.pi_matrix(a*D+a*a*K, C+b*H+a*p*K+a*b*K, base.B)
    moved = pi.subs(b, b-p)
    normal = regular.pi_matrix(a*D+a*a*K, C-p*H+b*H+a*b*K, base.B)
    base.zero(moved-normal)
    gamma, delta = s.symbols('gamma delta')
    target_map = s.Matrix([c, d-(gamma+delta*c)/2])
    change = target_map.jacobian((c, d))
    vertical = s.Matrix([0, gamma+delta*c-2*d])
    inverse = {d: d+(gamma+delta*c)/2}
    base.zero((change*vertical).subs(inverse)-g.field(C0))
    base.zero(change*g.field(K)-g.field(K))
    print('P-proportional source translation and the full C target normalization: PASS', flush=True)


def affine_kernel(equations, variables, vectors):
    A, rhs = s.linear_eq_to_matrix(equations, variables)
    assert rhs == s.zeros(rhs.rows, 1)
    columns = s.Matrix.hstack(*[s.Matrix(v) for v in vectors])
    assert columns.rank() == len(vectors) == len(variables)-A.rank()
    base.zero(A*columns)


def full_linear_reduction():
    """The first slice has dimensions 2, 6 and 4 in successive steps."""
    Z, zs = g.generic('z')
    # C=C0+Z: q_P and [K,C]=2K leave precisely gamma+delta*c vertically.
    base.zero(g.comm(K, C0)-2*K)
    eqC = list(g.comm(K, Z))+base.coeffs([g.wedge(g.field(Z), g.field(K))], (c, d))
    affine_kernel(eqC, zs, [g.coefficients(base.E(2, 0)),
                             g.coefficients(base.E(2, 1))])
    D, ds = g.generic('x')
    H = g.comm(D, C0)
    qK = g.lie(g.field(K), base.B)+g.wedge(g.field(D), g.field(K))
    qC = g.lie(g.field(C0), base.B)+g.wedge(g.field(C0), g.field(H))
    variables = tuple(ds)+tuple(base.bs)
    first = base.coeffs([qK, qC], (c, d))
    f0, f1, f2, r0, r1, h = s.symbols('f0 f1 f2 r0 r1 h')
    F, R = f0+f1*c+f2*c*c, r0+r1*c
    normalD = g.projective(p0=-f0, p1=-f1, p3=-f2,
                           q0=r0, q1=r1, q2=h)
    normalB = d*F

    def vector(t):
        pure = s.Poly(s.diff(normalB, t), c, d)
        return g.coefficients(normalD.diff(t))+[
            pure.coeff_monomial(base.B.diff(x)) for x in base.bs]

    affine_kernel(first, variables, [vector(t) for t in (f0, f1, f2, r0, r1, h)])
    highest = list(g.comm(D, K)+g.comm(K, H))
    affine_kernel(first+highest, variables, [vector(t) for t in (f0, f1, r0, r1)])
    # The displayed scalar operator retains exactly the d-linear part.
    scalar = -2*d*s.diff(base.B, d)+2*base.B+4*d*d*s.diff(base.B, d, 2)
    for n in range(4):
        assert s.Poly(scalar, d).coeff_monomial(d**n) == s.expand(
            2*(2*n-1)*(n-1)*s.Poly(base.B, d).coeff_monomial(d**n))
    print('Full C kernel, all 10 B coefficients, and complete 6 -> 4 parameter linear reduction: PASS', flush=True)


def residual_and_membership():
    f0, f1, r0, r1, eps = s.symbols('f0 f1 r0 r1 eps')
    F, R = f0+f1*c, r0+r1*c
    D = g.projective(p0=-f0, p1=-f1, q0=r0, q1=r1)
    H = 2*g.projective(q0=r0, q1=r1)
    B = d*F
    base.zero(g.comm(D, C0)-H)
    base.zero(g.comm(K, C0)-2*K)
    base.zero(g.comm(D, K)+g.comm(K, H))
    base.zero(g.field(g.comm(D, H))-s.Matrix([0, 2*F*s.diff(R, c)]))
    base.zero([g.lie(g.field(D), B)-F*R, g.lie(g.field(H), B)-2*F*R])
    pure = [g.lie(g.field(D), B),
            g.lie(g.field(K), B)+g.wedge(g.field(D), g.field(K)),
            g.lie(g.field(C0), B)+g.wedge(g.field(C0), g.field(H)),
            g.wedge(g.field(C0), g.field(K)),
            g.lie(g.field(H), B)]
    equations = list(g.comm(D, H))+base.coeffs(pure, (c, d))
    expected = [f0*r0, f0*r1, f1*r0, f1*r1]
    g.same_ideal(equations, expected, (f0, f1, r0, r1))
    pi = regular.pi_matrix(a*D+a*a*K, C0+b*H+a*b*K, B)
    displayed = g.six([a, -a*F, a*R+a*a, 0, a*b-2*d+2*b*R, d*F])
    base.zero(pi-displayed)
    g.same_ideal(base.coeffs(base.jacobi(pi), base.coords), expected, (f0, f1, r0, r1))
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    base.zero([pf-a*F*(a*b-d+2*b*R)])
    base.zero(base.jacobi(pi.subs({f0: 0, f1: 0})))
    assert s.expand(pf.subs({f0: 0, f1: 0})) == 0
    piF = pi.subs({r0: 0, r1: 0})
    base.zero(base.jacobi(piF))
    g.globality(pi, (f0, f1, r0, r1))
    # c'=f0+f1*c, followed by factor exchange and scalar 1/f1.
    change_map = s.Matrix([f0+f1*c, d, a, b])
    change = change_map.jacobian(base.coords)
    inverse = {a: c, b: d, c: (a-f0)/f1, d: b}
    moved = (change*piF*change.T/f1).subs(inverse, simultaneous=True)
    triangle = g.six([a*b, a*c, 0, -c*c/f1, (2*b-c*d)/f1, c/f1])
    base.zero([s.cancel(x) for x in moved-triangle])
    A0 = g.projective(p1=1)
    targetH = g.projective(q0=2/f1)
    Q = g.projective(p3=-1/f1)
    triangular = regular.pi_matrix(a*A0, b*targetH+Q, c/f1)
    triangular[0, 1], triangular[1, 0] = a*b, -a*b
    base.zero(triangle-triangular)
    # A polynomial family, regular even when eps=f0=0.
    bridge = piF.subs(f1, eps)
    base.zero(base.jacobi(bridge))
    base.zero(bridge.subs(eps, 0)-piF.subs(f1, 0))
    g.globality(bridge, (f0, eps))
    print('Exact residual ideal, both closed-point branches, Pfaffian and full global Jacobi: PASS', flush=True)
    print('All six transformed coefficients in the one-affine triangle slice and constant-F deformation: PASS', flush=True)


def nonproportional_input():
    """A certified input, not an assertion of a new component or exhaustion."""
    h, t, z, u, v, eps = s.symbols('h t z u v eps')
    D = g.projective(q0=h, q1=t)
    H = g.projective(q0=2*h)
    C = g.projective(p0=z, p1=-h, p3=t, q0=u, q1=v, q2=-2)
    P = g.projective(p1=1)
    B = z+h*h*c
    pi = regular.pi_matrix(a*D+a*a*K, C+b*H+a*P+a*b*K, B)
    expected = [t*(h-1), t*z, z*(h+1)*(h+2)]
    g.same_ideal(base.coeffs(base.jacobi(pi), base.coords), expected, (h, t, z, u, v))
    g.globality(pi, (h, t, z, u, v))
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    base.zero([pf-a*(c*(a+t*c)**2+z*(a+t*c+h+1))])
    for rule in ({h: 1, z: 0}, {h: -1, t: 0},
                 {h: -2, t: 0}, {t: 0, z: 0}):
        base.zero(base.jacobi(pi.subs(rule)))
    # The t=z=0 family, unlike the other listed inputs, is assigned:
    # h != 0 gives a highest-zero double-line slice after factor exchange.
    pi0 = pi.subs({t: 0, z: 0})
    change = s.Matrix([c, d, a, b]).jacobian(base.coords)
    moved = (change*pi0*change.T/(h*h)).subs(
        {a: c, b: d, c: a, d: b}, simultaneous=True)
    Dnew = g.projective(q0=1/h, q1=-1/(h*h))
    Hnew = g.projective(q0=2/(h*h))
    Pnew = g.projective(q0=-v/(h*h))
    Cnew = g.projective(p1=-1/h, p3=-1/(h*h),
                        q0=-u/(h*h), q2=-2/h)
    highest_zero = regular.pi_matrix(a*Dnew, Cnew+b*Hnew+a*Pnew, c/(h*h))
    base.zero([s.cancel(x) for x in moved-highest_zero])
    base.zero(base.jacobi(pi0.subs(h, eps)))
    print('Nonproportional-P input: exact three-equation slice and four global Poisson branches: PASS', flush=True)
    print('Its t=z=0 branch reduces to highest-zero; other branches are handled in the semisimple-P and mixed-double checkers.', flush=True)


def main():
    transformations()
    full_linear_reduction()
    residual_and_membership()
    nonproportional_input()
    print('Minimal K, L=0, P in C*K: complete normalized slice and membership inputs certified.')


if __name__ == '__main__':
    main()
