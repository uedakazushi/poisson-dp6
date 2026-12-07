"""Exact triangle-pure Jacobi system and boundary nilpotent-pencil reduction.

2026-12-07 / v0.35. Python 3 + SymPy, rational polynomial identities only.
All 64 mixed and 10 second-pure coefficients remain independent.  This checks
the reduction, not a solution or primary decomposition of its nonlogarithmic
coefficient ideal.  Importing the shared global-field model runs no old checks.
"""
import sympy as s
import check_product_order_two_pencil_tangent as base

a, b, c, d = base.coords
M, U, V = base.matrices, base.U, base.V


def zero(expressions):
    assert all(s.expand(q) == 0 for q in expressions)


def comm(x, y):
    return x*y-y*x


def field(matrix):
    y = s.Matrix([1, c, d])
    w = matrix*y
    return s.Matrix([w[1]-c*w[0], w[2]-d*w[0]])


def curvature_coefficients():
    q = lambda i, j: comm(M[i], M[j])
    return {
        (0, 0): q(3, 2),
        (1, 0): q(3, 0)+q(5, 2)-M[3],
        (0, 1): q(1, 2)+q(3, 4)-M[2],
        (2, 0): q(3, 6)+q(5, 0)-M[5],
        (0, 2): q(1, 4)+q(7, 2)-M[4],
        (1, 1): q(1, 0)+q(3, 7)+q(5, 4)+q(6, 2),
        (3, 0): q(5, 6),
        (0, 3): q(7, 4),
        (2, 1): q(1, 6)+q(5, 7)+q(6, 0)+M[6],
        (1, 2): q(1, 7)+q(6, 4)+q(7, 0)+M[7],
    }


BRACKETS = [
    [(2, 2, 6), (1, 3, 7), (-1, 4, 5)],
    [(1, 2, 6), (2, 3, 7), (1, 4, 5)],
    [(-1, 0, 2), (1, 3, 4)],
    [(-1, 1, 3), (1, 2, 5)],
    [(-1, 0, 4), (1, 1, 4), (1, 2, 7)],
    [(1, 0, 5), (-1, 1, 5), (1, 3, 6)],
    [(1, 0, 6), (1, 5, 7)],
    [(1, 1, 7), (1, 4, 6)],
]


def exact_jacobi_system():
    cc = curvature_coefficients()
    curvature = a*b*(U.diff(a)+V.diff(b))-b*U-a*V+comm(V, U)
    zero(curvature-sum((a**i*b**j*q for (i, j), q in cc.items()), s.zeros(3)))
    source = base.source
    for i in range(8):
        for j in range(i+1, 8):
            p, q = source[i]
            r, t = source[j]
            bracket = s.Matrix([
                p*s.diff(r, a)+q*s.diff(r, b)-r*s.diff(p, a)-t*s.diff(p, b),
                p*s.diff(t, a)+q*s.diff(t, b)-r*s.diff(q, a)-t*s.diff(q, b)])
            expected = s.zeros(2, 1)
            for k, entries in enumerate(BRACKETS):
                for coefficient, ii, jj in entries:
                    if (i, j) == (ii, jj):
                        expected += coefficient*s.Matrix(source[k])
            zero(bracket-expected)
    fields = [field(q) for q in M]
    cubics = []
    for k, entries in enumerate(BRACKETS):
        p, q = fields[k]
        polynomial = (p*s.diff(base.B, c)+q*s.diff(base.B, d)
                      -(s.diff(p, c)+s.diff(q, d))*base.B)
        polynomial += sum(coefficient*s.det(s.Matrix.hstack(fields[i], fields[j]))
                          for coefficient, i, j in entries)
        polynomial = s.expand(polynomial)
        assert s.Poly(polynomial, c, d).total_degree() <= 3
        cubics.append(polynomial)
    pi = base.bivector(U, V)
    pi[0, 1], pi[1, 0] = a*b, -a*b
    jacobi = base.jacobi(pi)
    zero(s.Matrix(jacobi[:2])-field(curvature))
    zero([jacobi[2]-sum(source[k][0]*cubics[k] for k in range(8)),
          jacobi[3]-sum(source[k][1]*cubics[k] for k in range(8))])
    print('All 64+10 coefficients: ten curvature matrices and eight cubic Jacobi identities PASS', flush=True)


def boundary_pencils():
    t = s.symbols('t', nonzero=True)
    cc = curvature_coefficients()
    pa, ka = M[2]+t*M[4], M[1]+M[3]/t+t*M[7]
    pb, kb = M[3]+t*M[5], M[0]+M[2]/t+t*M[6]
    pi, ki = M[6]+t*M[7], M[1]-M[0]+M[5]/t-t*M[4]
    zero(comm(ka, pa)-pa-cc[0, 0]/t-cc[0, 1]-t*cc[0, 2]-t*t*cc[0, 3])
    zero(comm(kb, pb)+pb+cc[0, 0]/t+cc[1, 0]+t*cc[2, 0]+t*t*cc[3, 0])
    zero(comm(ki, pi)+pi-cc[2, 1]-t*cc[1, 2]-cc[3, 0]/t-t*t*cc[0, 3])
    # At infinity use u=1/a, v=b/a, including the sign A'=-uv.
    u, v = s.symbols('u v')
    uu = (-u*u*U.subs({a: 1/u, b: v/u}, simultaneous=True)).applyfunc(s.expand)
    vv = (u*V.subs({a: 1/u, b: v/u}, simultaneous=True)
          -u*v*U.subs({a: 1/u, b: v/u}, simultaneous=True)).applyfunc(s.expand)
    zero(uu.subs(u, 0)+M[6]+v*M[7])
    zero(vv.subs(u, 0)-v*(M[1]-M[0])-M[5]+v*v*M[4])
    print('Three boundary commutator identities, including infinity chart: PASS', flush=True)


def nilpotent_normal_forms():
    E = base.E
    n, j = E(0, 1)+E(1, 2), E(1, 0)-E(2, 1)
    x, y = s.symbols('x y')
    pairs = [(E(0, 1), E(1, 2)), (n, E(0, 2)),
             (E(0, 1), E(0, 2)), (E(0, 2), E(1, 2)), (n, j)]
    for aa, bb in pairs:
        p = x*aa+y*bb
        zero([s.trace(p), s.trace(p*p), p.det()])
        zero(p**3)
    p, q, r, z, t, w = s.symbols('p q r z t w')
    bb = s.Matrix([[p, q, r], [z, t, w], [0, -z, -p-t]])
    zero([s.trace(n*bb), s.trace(n*n*bb),
          s.trace(bb*bb)/2-(p*p+p*t+t*t+z*(q-w)),
          s.trace(n*bb*bb)-z*(2*p+t)])
    expn = s.eye(3)+x*n+x*x*n*n/2
    invn = s.eye(3)-x*n+x*x*n*n/2
    conjugate = expn*bb*invn
    zero([conjugate[0, 0]-(p+x*z), conjugate[1, 1]-(t-2*x*z),
          conjugate[2, 2]-(-p-t+x*z)])
    # Nontriangular branch z!=0, retaining q,p,z: exact normalizing conjugation.
    nontri = bb.subs({t: -2*p, w: q+3*p*p/z, r: p**3/z**2})
    normal = (expn*nontri*invn).subs(x, -p/z).applyfunc(s.cancel)
    zero([s.cancel(z0) for z0 in normal-(q+3*p*p/(2*z))*n-z*j])
    zero(expn*E(0, 1)*invn-E(0, 1)+x*E(0, 2))
    print('Five nilpotent-pencil forms and complete regular-element normalization identities: PASS', flush=True)


def logarithmic_branch():
    sub = {symbol: 0 for i in range(2, 8) for symbol in base.xs[8*i:8*i+8]}
    zero(U.subs(sub)-a*M[0])
    zero(V.subs(sub)-b*M[1])
    for ij, q in curvature_coefficients().items():
        zero(q.subs(sub)-(comm(M[1], M[0]) if ij == (1, 1) else s.zeros(3)))
    alpha, beta = s.symbols('alpha beta')
    x = s.Matrix([alpha*c, beta*d])
    for i in range(4):
        for j in range(4-i):
            monomial = c**i*d**j
            derivative = x[0]*s.diff(monomial, c)+x[1]*s.diff(monomial, d)-(alpha+beta)*monomial
            assert s.expand(derivative-((i-1)*alpha+(j-1)*beta)*monomial) == 0
    print('Entire logarithmic branch and simultaneous diagonal weight equations: PASS', flush=True)


def main():
    exact_jacobi_system()
    boundary_pencils()
    nilpotent_normal_forms()
    logarithmic_branch()
    print('Triangle-pure structural reduction PASS; nonlogarithmic solution ideals and memberships remain open.')


if __name__ == '__main__':
    main()
