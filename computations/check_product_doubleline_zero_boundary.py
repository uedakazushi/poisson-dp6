"""Full zero-boundary equations, including both highest source coefficients.

2026-12-08 / v0.46. Python 3 + SymPy; universal polynomial identities.
The affine subcase K=L=0 is assigned by the geometric results in the
manuscript.  The equations below are necessary and sufficient, not a
classification of their solutions when K or L is nonzero.
"""
import sympy as s
import check_product_doubleline_log_general as general

base, regular = general.base, general.regular
a, b, c, d = base.coords


def main():
    names = ('C', 'D', 'H', 'P', 'K', 'L')
    data = [general.generic(name.lower()) for name in names]
    C, D, H, P, K, L = [item[0] for item in data]
    parameters = tuple(x for _, group in data for x in group)+tuple(base.bs)
    U = a*D+a*a*K+a*b*L
    V = C+b*H+a*P+a*b*K+b*b*L
    pi = regular.pi_matrix(U, V, base.B)
    comm, field, wedge, lie = general.comm, general.field, general.wedge, general.lie
    flat = a*(H-comm(D, C)
              +a*(2*K-comm(D, P)-comm(K, C))
              +b*(2*L-comm(D, H)-comm(L, C))
              -a*a*comm(K, P)
              -a*b*(comm(D, K)+comm(K, H)+comm(L, P))
              -b*b*(comm(D, L)+comm(L, H)))
    cc, dd, hh, pp, kk, ll = map(field, (C, D, H, P, K, L))
    qD = lie(dd, base.B)+wedge(cc, ll)
    qK = lie(kk, base.B)+wedge(dd, kk)+wedge(pp, ll)
    qL = lie(ll, base.B)+wedge(hh, ll)
    qC = lie(cc, base.B)+wedge(cc, hh)
    qP = lie(pp, base.B)+wedge(dd-hh, pp)+wedge(cc, kk)
    qH = lie(hh, base.B)+2*wedge(cc, ll)
    expected = list(field(flat))+[a*qD+a*a*qK+a*b*qL,
                                 qC+a*qP+b*qH+a*b*qK+b*b*qL]
    actual = base.jacobi(pi)
    base.zero([x-y for x, y in zip(actual, expected)])
    general.globality(pi, parameters)
    print('All 48 mixed and 10 pure coefficients: full Jacobi = six matrix and six pure identities: PASS')
    # The earlier affine input is obtained by a literal polynomial substitution.
    zero_highest = {x: 0 for _, group in data[4:] for x in group}
    affine = regular.pi_matrix(a*D, C+b*H+a*P, base.B)
    base.zero(pi.subs(zero_highest)-affine)
    print('Highest-zero specialization K=L=0 agrees with the full Jordan reduction: PASS')


if __name__ == '__main__':
    main()
