"""Two concurrent pure cubics with both center pairs zero: finite reduction.

2026-12-10 / v0.67. Python 3 + SymPy; no scratch inputs.
Checks the projected-field identities, the exhaustive normalized nonzero
projection contradiction (including the exceptional flat values p=0,2),
and the exact sixteen-equation input when pi_ac=0. The geometric passage
to the normalized chart uses boundary nilpotence and actual S3 maps.
This does not classify the nonzero-F,G part of the remaining finite input.
"""
import sympy as s
import check_product_concurrent_pure_reduction as full
import check_product_concurrent_zero_center as zero_center

base = full.base
a, b, c, d = base.coords
E = base.E


def nil_parabolic(values):
    u, v, w, r, t = values
    return s.Matrix([[u, v, 0], [w, -u, 0], [r, t, 0]])


def parabolic(values):
    u, v, w, z, r, t = values
    return s.Matrix([[u, v, 0], [w, z, 0], [r, t, -u-z]])


def projected_identities():
    P, C, K = [nil_parabolic(s.symbols(name+'0:5')) for name in ['p', 'c', 'k']]
    fields = [full.field(M) for M in [P, C, K]]
    for field in fields:
        full.zero([s.diff(field[1], d)-s.diff(field[0], c)/2])
    matrices = [C, base.matrices[1], P, base.matrices[3], s.zeros(3),
                base.matrices[5], K, s.zeros(3)]
    cubics = full.cubic_equations(matrices, c*(c-1))
    fp, fc, fk = [field[0] for field in fields]
    wronskian = lambda f, g: s.expand(f*s.diff(g, c)-s.diff(f, c)*g)
    full.zero([s.diff(cubics[0], d)-wronskian(fp, fk),
               s.diff(cubics[2], d)-wronskian(fp, fc)/2,
               s.diff(cubics[6], d)-wronskian(fc, fk)/2])
    print('Projected nilpotent fields: exact pairwise Wronskian identities: PASS', flush=True)


def nonzero_projection_normalization():
    p, x, y, u, v, r, t = s.symbols('p x y u v r t')
    P = E(1, 0)+p*E(2, 1)
    C = x*P+u*E(2, 0)+v*E(2, 1)
    K = y*P+r*E(2, 0)+t*E(2, 1)
    matrices = [C, s.zeros(3), P, s.zeros(3), s.zeros(3),
                s.zeros(3), K, s.zeros(3)]
    cubics = full.cubic_equations(matrices, c*(c-1))
    full.zero([cubics[0]-(2*c*t+2*c*x+2*r-x),
               cubics[2]-(c*v+2*c+u-1)])
    rule = {u: 1, v: -2, r: x/2, t: -x}
    full.zero([cubics[6].subs(rule, simultaneous=True)
               -(2*y-x*x/2)*(2*c-1)])
    T = E(2, 0)-2*E(2, 1)
    C, K = x*P+T, x*x*P/4+x*T/2
    full.zero([full.field(P+a*C+a*a*K)[0]-(1+x*a/2)**2])
    # For x=-2 the stated actual source projectivity sends the zero at a=1
    # to infinity. The target d sign and the global sign retain both pure cubics.
    U = P+a*C.subs(x, -2)+a*a*K.subs(x, -2)
    V = base.matrices[3]+a*base.matrices[5]+b*(base.matrices[1]+a*K.subs(x, -2))
    pi = base.bivector(U, V, c*(c-1))
    pi[0, 1], pi[1, 0] = a*(a-1), -a*(a-1)
    moved = -zero_center.push(pi, [a/(a-1), b/(a-1), c, -d],
                             {a: a/(a-1), b: b/(a-1), d: -d})
    full.zero([moved[0, 1]-a*(a-1), moved[2, 3]-c*(c-1),
               moved[0, 2]-1, moved[0, 3]+p*c-a*(1-2*c)])
    print('Nonzero projection: universal P,C,K completion and actual x=-2 to x=0 map: PASS', flush=True)


def constant_pivot_contradiction():
    p, delta = s.symbols('p delta')
    P, T = E(1, 0)+p*E(2, 1), E(2, 0)-2*E(2, 1)
    full.zero(P*T-T*P-2*E(2, 0))
    # Centralizing P,T forces centralization of their commutator. The first
    # solve below has constant rational coefficients; the last entry forces m13=0.
    D = base.matrices[1]
    variables = base.xs[8:16]
    answer = next(iter(s.linsolve(list(D*T-T*D)
                    +list(D*E(2, 0)-E(2, 0)*D), variables)))
    D = D.subs(dict(zip(variables, answer)), simultaneous=True)
    full.zero(D-base.xs[11]*E(2, 0)-base.xs[13]*E(2, 1))
    full.zero(D*P-P*D-base.xs[13]*E(2, 0))

    qv, sv = s.symbols('q0:6'), s.symbols('s0:6')
    matrices = [T, delta*E(2, 0), P, parabolic(qv), s.zeros(3),
                parabolic(sv), s.zeros(3), s.zeros(3)]
    equations = [s.expand(v) for M in full.curvature_coefficients(matrices).values() for v in M if v]
    unknown = [qv[i] for i in [0, 1, 2, 3, 5]]+[sv[i] for i in [0, 1, 2, 3]]
    # Every elimination below divides only by a nonzero rational constant.
    while unknown:
        found = False
        for variable in unknown:
            for equation in equations:
                coefficient = s.diff(equation, variable)
                if coefficient and coefficient.is_Rational:
                    value = s.expand(variable-equation/coefficient)
                    rule = {variable: value}
                    matrices = [M.subs(rule).applyfunc(s.expand) for M in matrices]
                    equations = list(dict.fromkeys(s.expand(q.subs(rule)) for q in equations))
                    equations = [q for q in equations if q]
                    unknown.remove(variable)
                    found = True
                    break
            if found:
                break
        assert found, unknown
    q2 = (2-p)*(delta+1)/4-sv[5]/2
    Q = s.Matrix([[(p+4)/6, 0, 0], [q2, (p-2)/6, 0],
                  [qv[4], p*q2, -(p+1)/3]])
    S = s.Matrix([[-s.Rational(5, 3), 0, 0], [-delta/2-1, s.Rational(1, 3), 0],
                  [sv[4], sv[5], s.Rational(4, 3)]])
    full.zero(matrices[3]-Q)
    full.zero(matrices[5]-S)
    assert all(s.cancel(q/(p*(p-2))).is_Rational for q in equations)
    cubics = full.cubic_equations(matrices, c*(c-1))
    assert s.Poly(cubics[3], c, d).coeff_monomial(d) == 3
    full.zero([cubics[5]-(6*c*c-6*c-delta*delta+4)/2])
    print('Nonzero projection: constant-pivot reduction retains p=0,2; final cubic coefficient 3 excludes both: PASS', flush=True)


def finite_input():
    f, g = s.symbols('f0:6'), s.symbols('g0:6')
    d0, d1, h0, h1 = s.symbols('d0 d1 h0 h1')
    z0, z1, z2, z3 = s.symbols('z0:4')
    A, B = a*(a-1), c*(c-1)
    F = f[0]+f[1]*c+a*(f[2]+f[3]*c)+a*a*(f[4]+f[5]*c)
    G = g[0]+g[1]*c+g[2]*c*c+a*(g[3]+g[4]*c+g[5]*c*c)
    p = d0+d1*c+a*(f[4]+f[5]*c)
    q = h0+h1*a+(g[2]+a*g[5])*c
    H0 = z0+z1*a+z2*c+z3*a*c
    pi = zero_center.matrix([A, 0, F, G, H0+b*p+d*q, B])
    zero_center.globality(pi)
    # With zero projected P,C,K, the D-cubic is Lie_D B=0. Its full sl3
    # kernel is exactly the two vertical translations; no parameter is divided.
    raw_D = base.matrices[1]
    raw_fields = full.field(raw_D)
    lie_D = (raw_fields[0]*s.diff(B, c)+raw_fields[1]*s.diff(B, d)
             -(s.diff(raw_fields[0], c)+s.diff(raw_fields[1], d))*B)
    answer = next(iter(s.linsolve(base.coeffs([lie_D], (c, d)), base.xs[8:16])))
    reduced_D = raw_D.subs(dict(zip(base.xs[8:16], answer)), simultaneous=True)
    full.zero(reduced_D-base.xs[11]*E(2, 0)-base.xs[13]*E(2, 1))
    Q = s.Matrix([[-(g[1]+h0)/3, -g[2], 0], [g[0], (2*g[1]-h0)/3, 0],
                  [z0, z2, (-g[1]+2*h0)/3]])
    S = s.Matrix([[-(g[4]+h1)/3, -g[5], 0], [g[3], (2*g[4]-h1)/3, 0],
                  [z1, z3, (-g[4]+2*h1)/3]])
    P, C, K = [f[i]*E(2, 0)+f[i+1]*E(2, 1) for i in [0, 2, 4]]
    D = d0*E(2, 0)+d1*E(2, 1)
    from_matrices = base.bivector(P+a*C+a*a*K, Q+a*S+b*(D+a*K), B)
    from_matrices[0, 1], from_matrices[1, 0] = A, -A
    full.zero(from_matrices-pi)
    first = s.expand(A*(p+s.diff(F, a))-s.diff(A, a)*F+F*q-G*s.diff(F, c))
    second = s.expand(G*s.diff(B, c)+G*p-B*(q+s.diff(G, c))-F*s.diff(G, a))
    full.zero(s.Matrix(base.jacobi(pi))-s.Matrix([0, first, 0, second]))
    variables = (*f, *g, d0, d1, h0, h1)
    equations = full.base.coeffs([first, second], (a, c))
    assert len(equations) == 16
    assert all(s.Poly(eq, *variables).total_degree() <= 2 for eq in equations)
    assert set().union(*(eq.free_symbols for eq in equations)) == set(variables)
    # F=0 first forces p=0; the second equation then has only the zero solution.
    remaining = [e.subs(dict.fromkeys((*f, d0, d1), 0)) for e in equations]
    solution = s.linsolve(remaining, (*g, h0, h1))
    assert solution == s.FiniteSet((0,)*8)
    print('pi_ac=0: complete vertical-D kernel, all matrix coefficients and exact 16-quadratic input: PASS', flush=True)
    print('F=0 implies G=p=q=0, the previously assigned logarithmic branch: PASS', flush=True)


def main():
    projected_identities()
    nonzero_projection_normalization()
    constant_pivot_contradiction()
    finite_input()
    print('Both-center-zero concurrent pair: exact finite reduction only; nonzero F,G membership remains open.')


if __name__ == '__main__':
    main()
