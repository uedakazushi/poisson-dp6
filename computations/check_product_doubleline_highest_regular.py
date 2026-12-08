"""Exclude a regular nilpotent highest coefficient in the full zero boundary.

2026-12-08 / v0.47. Python 3 + SymPy; exact universal identities.
All entries of L and all ten coefficients of B are retained.  The proof
uses three pure-equation coefficients and three matrix entries; no finite
sample, localization in the remaining coefficients, or Groebner output is
needed.  Geometric coordinate changes and closed-point conclusions are
explained in the corresponding manuscript section.
"""
import sympy as s
import check_product_doubleline_log_general as general

base = general.base
a, b, c, d = base.coords
comm, field, wedge, lie = general.comm, general.field, general.wedge, general.lie
N = base.E(1, 0)+base.E(2, 1)
J = s.diag(2, 0, -2)


def traceless(matrix):
    return matrix-s.eye(3)*s.trace(matrix)/3


def generic_entries(prefix):
    z = s.symbols(prefix+'00 '+prefix+'01 '+prefix+'02 '+prefix+'10 '
                  +prefix+'11 '+prefix+'12 '+prefix+'20 '+prefix+'21')
    return s.Matrix([[z[0], z[1], z[2]], [z[3], z[4], z[5]],
                     [z[6], z[7], -z[0]-z[4]]]), z


def normalization():
    D, variables = generic_entries('d')
    L, _ = generic_entries('l')
    p, q, u, v, x, y, t, r = s.symbols('p q u v x y t r')
    P = p*N+q*N*N
    C = p*D+q*traceless(D*N+N*D)+J+u*N+v*N*N
    base.zero(comm(N, P))
    base.zero(comm(D, P)+comm(N, C)-2*N)
    operator, _ = s.linear_eq_to_matrix(list(comm(N, D)), variables)
    assert operator.rank() == 6
    assert s.Matrix.hstack(N.reshape(9, 1), (N*N).reshape(9, 1)).rank() == 2

    # The translation b'=b+p eliminates the N-coefficient of P.
    C0, _ = generic_entries('c')
    H0, _ = generic_entries('h')
    U = a*D+a*a*N+a*b*L
    V = C0+b*H0+a*P+a*b*N+b*b*L
    newD, newH, newC, newP = D-p*L, H0-2*p*L, C0-p*H0+p*p*L, P-p*N
    base.zero(U.subs(b, b-p)-(a*newD+a*a*N+a*b*L))
    base.zero(V.subs(b, b-p)-(newC+b*newH+a*newP+a*b*N+b*b*L))
    base.zero(newP-q*N*N)

    # a'=a/q and target diag(q^2,q,1) normalize q != 0 to 1.
    target = s.diag(q*q, q, 1)
    base.zero(q*target*N*target.inv()-N)
    base.zero(q*target*(q*N*N)*target.inv()-N*N)

    # The unipotent centralizer removes u and v without changing N or P.
    G = s.eye(3)+x*N+(y+x*x/2)*N*N
    newD = G*D*G.inv()
    difference = G*C*G.inv()-(p*newD+q*traceless(newD*N+N*newD)+J)
    base.zero(difference-(u+2*x)*N-(v+4*y)*N*N)
    H = D+traceless(L*N+N*L)+t*N+r*N*N
    base.zero(comm(D-H, N)+comm(L, N*N))
    print('Complete regular centralizers and legal translation/scaling/conjugation normalizations: PASS')


def zero_quadratic_centralizer():
    D, variables = generic_entries('d')
    H = comm(D, J)
    operator, rhs = s.linear_eq_to_matrix(list(comm(D-H, N)), variables)
    assert rhs == s.zeros(rhs.rows, 1) and operator.rank() == 6
    base.zero(comm(N-comm(N, J), N))
    base.zero(comm(N*N-comm(N*N, J), N))
    obstruction = wedge(field(J), field(N))
    assert s.expand(obstruction-(4*d-2*c*c)) == 0
    print('q=0: D lies in <N,N^2>, while the pure equation is 4d-2c^2=0: impossible')


def nonzero_quadratic_centralizer():
    D, _ = generic_entries('d')
    L, _ = generic_entries('l')
    t, r = s.symbols('t r')
    C = J+traceless(D*N+N*D)
    H = D+traceless(L*N+N*L)+t*N+r*N*N
    B = base.B
    beta = s.Poly(B, c, d).coeff_monomial(c*c*d)
    qK = lie(field(N), B)+wedge(field(D), field(N))+wedge(field(N*N), field(L))
    qP = lie(field(N*N), B)+wedge(field(D-H), field(N*N))+wedge(field(C), field(N))
    coefficients = (s.Poly(qP, c, d).coeff_monomial(c**3),
                    s.Poly(qK, c, d).coeff_monomial(c**3),
                    s.Poly(qP, c, d).coeff_monomial(c**2))
    base.zero([coefficients[0]+D[0, 2], coefficients[1]-beta+D[0, 1],
               coefficients[2]-beta-D[1, 2]-L[0, 2]+2])
    # These three coefficients imply the following two substitutions.
    rule = {D[0, 2]: 0, D[1, 2]: 2-D[0, 1]-L[0, 2]}
    R1 = (comm(D, C)-H).subs(rule, simultaneous=True)
    R2 = (comm(D, H)+comm(L, C)-2*L).subs(rule, simultaneous=True)
    base.zero([R1[0, 1]+R1[1, 2]-L[0, 2]+6])
    base.zero([R2[0, 2]+6*L[0, 2]])
    assert s.expand(6*(R1[0, 1]+R1[1, 2])+R2[0, 2]) == -36
    print('q!=0: all L and B retained; three pure coefficients and three matrix entries give -36=0: impossible')


def main():
    normalization()
    zero_quadratic_centralizer()
    nonzero_quadratic_centralizer()
    print('A regular nilpotent highest coefficient K cannot occur in a global Poisson solution: PASS')


if __name__ == '__main__':
    main()
