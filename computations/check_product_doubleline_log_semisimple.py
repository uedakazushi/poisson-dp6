"""All semisimple residues, including the zero-residue affine slice.

2026-12-08 / v0.42. Python 3 + SymPy, no external inputs.
This verifies the full nonregular semisimple formulas, with every invariant
second-pure coefficient and every resonance retained.  The zero-residue
double-line family belongs to the two components proved in
product_doubleline_hamiltonian.tex; other cubic types use the stated theorems.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_regular as regular

base, engine = regular.base, regular.engine
a, b, c, d = base.coords


def field(M):
    value = M*s.Matrix([1, c, d])
    return s.Matrix([value[1]-c*value[0], value[2]-d*value[0]])


def lie(v, B):
    return s.expand(v[0]*s.diff(B, c)+v[1]*s.diff(B, d)
                    -B*(s.diff(v[0], c)+s.diff(v[1], d)))


def central(alpha, f0, f1, f2):
    return s.Matrix([[-alpha-f1, 0, -3*f2],
                     [0, 2*alpha-f1, 0],
                     [3*f0, 0, 2*f1-alpha]])/3


def nonregular_semisimple():
    lam, alpha, beta, eps = s.symbols('lam alpha beta eps')
    fs, gs, qs = s.symbols('f0:3'), s.symbols('g0:3'), s.symbols('q0:3')
    f, g, q = [sum(x*d**i for i, x in enumerate(v)) for v in (fs, gs, qs)]
    D = central(lam, 0, 0, 0)
    C, P = central(alpha, *fs), central(beta, *gs)
    base.zero(D*C-C*D)
    base.zero(D*P-P*D)
    base.zero(field(C)-s.Matrix([c*(alpha+fs[2]*d), f]))
    base.zero(field(P)-s.Matrix([c*(beta+gs[2]*d), g]))
    # All commuting trace-zero matrices are retained: centralizer dimension 4.
    xx = s.symbols('x0:8')
    M = sum((x*v for x, v in zip(xx, base.target)), s.zeros(3))
    equations = list(D.subs(lam, 1)*M-M*D.subs(lam, 1))
    L, _ = s.linear_eq_to_matrix(equations, xx)
    assert L.rank() == 4
    # All ten pure coefficients are retained before invariance is imposed.
    inv = lie(field(D).subs(lam, 1), base.B)
    A, _ = s.linear_eq_to_matrix(base.coeffs([inv], (c, d)), base.bs)
    assert A.rank() == 7
    assert all(lie(field(D), c*d**j) == 0 for j in range(3))
    pi = regular.pi_matrix(a*D, C+a*P, c*q)
    expected = [0, 0, 0, c*(f*s.diff(q, d)-q*s.diff(f, d))
                +a*c*(g*s.diff(q, d)-q*s.diff(g, d)+lam*g)]
    base.zero([u-v for u, v in zip(base.jacobi(pi), expected)])
    eigen = s.Poly(q*s.diff(g, d)-g*s.diff(q, d)-lam*g, d)
    E, _ = s.linear_eq_to_matrix([eigen.coeff_monomial(d**i) for i in range(3)], gs)
    disc = qs[1]**2-4*qs[0]*qs[2]
    assert s.factor(E.det()+lam*(lam**2-disc)) == 0
    # In the g=0 branch the source shear removes P=(beta/lam)D.
    unipotent = s.Matrix([a, b-beta*a/lam, c, d]).jacobian(base.coords)
    moved = unipotent*pi.subs(dict.fromkeys(gs, 0))*unipotent.T
    normal = regular.pi_matrix(a*D, C, c*q)
    base.zero(moved-normal)
    bridge = regular.pi_matrix(a*D, (1+eps*b)*C, c*q)
    bridge[0, 1], bridge[1, 0] = a*(1+eps*b), -a*(1+eps*b)
    base.zero([u-v for u, v in zip(base.jacobi(bridge),
              [0, 0, 0, (1+eps*b)*c*(f*s.diff(q, d)-q*s.diff(f, d))])])
    # The two resonant eigenvectors have a triangular second pure and at
    # most one nonlogarithmic boundary after factor exchange.
    rho, eta, kappa = s.symbols('rho eta kappa')
    for sign, powers in [(-1, (kappa, 0, 0)), (1, (0, 0, kappa))]:
        rule = {lam: sign*rho, **dict(zip(fs, (0, eta, 0))),
                **dict(zip(gs, powers)), **dict(zip(qs, (0, rho, 0)))}
        resonant = pi.subs(rule, simultaneous=True)
        base.zero(base.jacobi(resonant))
        for mat in (D, C, P):
            mat = mat.subs(rule, simultaneous=True)
            assert mat[1, 0] == mat[1, 2] == 0  # c=0 is preserved.
            if sign == -1:
                assert mat[0, 1] == mat[0, 2] == 0  # infinity preserved.
            else:
                assert mat[2, 0] == mat[2, 1] == 0  # d=0 preserved.
    print('Nonregular semisimple centralizer, all 10 B coefficients, universal Jacobi: PASS')
    print('Nonzero resonance forces discriminant=lam^2; both one-boundary normal forms: PASS')
    print('Zero eigenvector branch: shear and universal triangle smoothing: PASS')


def zero_residue():
    xx = s.symbols('x0:8')
    M = sum((x*v for x, v in zip(xx, base.target)), s.zeros(3))
    v = field(M)
    candidates = [
        (c*d, [(c, 0), (0, d)], 2),
        (c*(c-1), [(0, 1), (0, c)], 2),
        (c, [(c, 0), (0, 1), (0, c)], 3),
        (s.S.One, [(1, 0), (0, 1), (c, -d), (d, 0), (0, c)], 5)]
    for B, expected, dim in candidates:
        L, _ = s.linear_eq_to_matrix(base.coeffs([lie(v, B)], (c, d)), xx)
        assert 8-L.rank() == dim
        for vec in expected:
            assert lie(s.Matrix(vec), B) == 0
    ps = s.symbols('p0:4')
    cs = s.symbols('u0:8')
    ds = s.symbols('v0:8')
    C = sum((x*v for x, v in zip(cs, base.target)), s.zeros(3))
    P = sum((x*v for x, v in zip(ds, base.target)), s.zeros(3))
    F = sum(ps[i]*a**i for i in range(4))
    pi = regular.pi_matrix(s.zeros(3), C+a*P, base.B)
    pi[0, 1], pi[1, 0] = F, -F
    base.zero([u-v for u, v in zip(base.jacobi(pi),
              [0, 0, 0, lie(field(C), base.B)+a*lie(field(P), base.B)])])
    print('Zero residue: full Jacobi and triangle/concurrent/double/triple stabilizers: PASS')



if __name__ == '__main__':
    nonregular_semisimple()
    zero_residue()
    print('All zero-residue memberships use the cubic-type proof and the double-line component theorem.')
