"""Full A=a boundary equations, highest pencil, and constant C normal forms.

2026-12-08 / v0.51. Python 3 + SymPy. No saved CAS input is used.
The matrices N,M describe the ordered boundary N+bM.  Fixing them leaves
all six other sl3 matrices (48 mixed coefficients) and all ten B terms.
"""
import sympy as s
import check_product_doubleline_log_general as g

base, regular, engine = g.base, g.regular, g.engine
a, b, c, d = base.coords
comm, field, lie, wedge = g.comm, g.field, g.lie, g.wedge


def matrices(N, M, D, C, H, P, K, L):
    return (N+b*M+a*D+a*a*K+a*b*L,
            C+b*H+a*P+a*b*K+b*b*L)


def conditions(N, M, D, C, H, P, K, L, B):
    F = {
        (0, 0): comm(N, C)+N,
        (0, 1): comm(N, H)+comm(M, C)+M,
        (0, 2): comm(N, L)+comm(M, H),
        (0, 3): comm(M, L),
        (1, 0): comm(N, P)+comm(D, C)-H,
        (1, 1): comm(N, K)+comm(M, P)+comm(D, H)+comm(L, C)-2*L,
        (1, 2): comm(M, K)+comm(D, L)+comm(L, H),
        (2, 0): comm(D, P)+comm(K, C)-2*K,
        (2, 1): comm(D, K)+comm(K, H)+comm(L, P),
        (3, 0): comm(K, P)}
    n, m, dd, cc, hh, pp, kk, ll = [
        field(X) for X in (N, M, D, C, H, P, K, L)]
    q = {
        'N': lie(n, B)+wedge(n, dd)+wedge(cc, m),
        'M': lie(m, B)+wedge(m, dd)+wedge(n, ll)+wedge(hh, m),
        'D': lie(dd, B)+2*wedge(n, kk)+wedge(cc, ll)+wedge(pp, m),
        'K': lie(kk, B)+wedge(dd, kk)+wedge(pp, ll),
        'L': lie(ll, B)+wedge(m, kk)+wedge(hh, ll),
        'C': lie(cc, B)+wedge(n, pp)+wedge(cc, hh),
        'H': lie(hh, B)+wedge(n, kk)+wedge(m, pp)+2*wedge(cc, ll),
        'P': lie(pp, B)+wedge(dd-hh, pp)+wedge(cc, kk)}
    return F, q


def constant_normal_forms():
    N = g.projective(p0=1)
    X, xs = g.generic('normal')
    p, q, r, sigma = s.symbols('p q r sigma')
    C = g.projective(p0=p, p1=1, p2=q, q0=r, q2=sigma)
    base.zero(comm(C, N)-N)
    A, rhs = s.linear_eq_to_matrix(list(comm(X, N)-N), xs)
    assert A.rank() == 4
    assert s.Matrix.hstack(*[C.diff(t).reshape(9, 1)
                            for t in (p, q, r, sigma)]).rank() == 4
    # H is an arbitrary centralizer element; the extra pure equation
    # N wedge L=0 cuts its four-dimensional centralizer down to dimension 2.
    AH, _ = s.linear_eq_to_matrix(list(comm(X, N)), xs)
    AL, _ = s.linear_eq_to_matrix(
        list(comm(X, N))+base.coeffs([wedge(field(N), field(X))], (c, d)), xs)
    assert AH.rank() == 4 and AL.rank() == 6
    ell0, ell1 = s.symbols('ell0 ell1')
    LL = g.projective(p0=ell0, p2=ell1)
    base.zero(list(comm(LL, N))+[wedge(field(N), field(LL))])

    def moved(vector, shift, shear, scale, translation):
        forward = s.Matrix([c+shift+shear*d, scale*d+translation])
        inverse = {c: c-shift-shear*(d-translation)/scale,
                   d: (d-translation)/scale}
        return (forward.jacobian((c, d))*vector).subs(
            inverse, simultaneous=True).applyfunc(s.cancel)

    vector = field(C)
    # sigma!=0,1; divisions are precisely by the declared nonzero values.
    shear = -q/(sigma-1)
    base.zero(moved(vector, p+shear*r, shear, 1, r/sigma)
              -s.Matrix([c, sigma*d]))
    # sigma=0: the translation coefficient either vanishes or is normalized.
    base.zero(moved(vector.subs({sigma: 0, r: 0}), p, q, 1, 0)
              -s.Matrix([c, 0]))
    base.zero(moved(vector.subs(sigma, 0), p+q*r, q, 1/r, 0)
              -s.Matrix([c, 1]))
    # sigma=1: the off-diagonal coefficient either vanishes or is normalized.
    base.zero(moved(vector.subs({sigma: 1, q: 0}), p, 0, 1, r)
              -s.Matrix([c, d]))
    base.zero(moved(vector.subs(sigma, 1), p-q*r, 0, q, q*r)
              -s.Matrix([c+d, d]))
    print('Constant E10: complete C affine space, centralizers, and all five legal normalization cases: PASS', flush=True)


def run():
    generic = [g.generic(name) for name in ('n', 'm', 'd', 'c', 'h', 'p', 'k', 'l')]
    N, M, D, C, H, P, K, L = data = [x[0] for x in generic]
    B = base.B
    U, V = matrices(*data)
    pi = regular.pi_matrix(U, V, B)
    F, q = conditions(*data, B)
    flat = sum((a**i*b**j*value for (i, j), value in F.items()), s.zeros(3))
    base.zero(a*(U.diff(a)+V.diff(b))-U-comm(U, V)+flat)
    expected = list(field(-flat))+[
        q['N']+b*q['M']+a*q['D']+a*a*q['K']+a*b*q['L'],
        q['C']+b*q['H']+a*q['P']+a*b*q['K']+b*b*q['L']]
    base.zero([x-y for x, y in zip(base.jacobi(pi), expected)])
    print('Full 64+10 input: all 10 matrix / 8 pure conditions are exactly Jacobi: PASS', flush=True)
    # The source and target projective-field bases are independent. The
    # two fixed source slots are exactly N=M_2 and M=M_4.
    assert s.Matrix.hstack(*[X.reshape(9, 1) for X in base.target]).rank() == 8
    assert len(set(base.source)) == 8
    assert base.source[2] == (1, 0) and base.source[4] == (b, 0)
    source_matrix = s.Matrix([
        [s.Poly(vector[component], a, b).coeff_monomial(monomial)
         for vector in base.source]
        for component in (0, 1) for monomial in (1, a, b, a*a, a*b, b*b)])
    assert source_matrix.rank() == 8
    print('Fixing ordered N,M leaves exactly 48 independent mixed coefficients and 10 pure terms: PASS', flush=True)

    t = s.symbols('t')
    new = (N, M, D-t*M, C+t*N, H+t*M,
           P+t*(D-H)-t*t*M, K-t*L, L)
    nU, nV = matrices(*new)
    forward = s.Matrix([a, b+t*a, c, d])
    jac = forward.jacobian(base.coords)
    moved = (jac*pi*jac.T).subs(b, b-t*a)
    base.zero(moved-regular.pi_matrix(nU, nV, B))
    nF, nq = conditions(*new, B)
    for (i, j), value in nF.items():
        expected_F = sum((s.binomial(j+ell, ell)*(-t)**ell*F.get((i-ell, j+ell), s.zeros(3))
                          for ell in range(i+1)), s.zeros(3))
        base.zero(value-expected_F)
    expected_q = {
        'N': q['N'], 'M': q['M'], 'D': q['D']-t*q['M'],
        'K': q['K']-t*q['L'], 'L': q['L'],
        'C': q['C']+t*q['N'], 'H': q['H']+t*q['M'],
        'P': q['P']+t*(q['D']-q['H'])-t*t*q['M']}
    base.zero([nq[name]-expected_q[name] for name in q])
    print('Boundary-preserving shear: exact six coefficients and all 10+8 residual transformation laws: PASS', flush=True)

    F20, F30 = F[2, 0], F[3, 0]
    base.zero([
        2*s.trace(K*K)+s.trace(K*F20)+s.trace(D*F30),
        2*s.trace(K**3)+s.trace(K*K*F20)+s.trace(D*(F30*K+K*F30))])
    print('Trace identities give K nilpotent; legal shear gives every element of <K,L> nilpotent: PASS', flush=True)
    constant_normal_forms()


if __name__ == '__main__':
    run()
