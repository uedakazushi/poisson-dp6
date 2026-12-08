"""2026-12-08 / v0.51: all bE10 double-line completions have rank two.

All 48 free mixed and 10 second-pure coefficients are retained initially.
Universal Jacobi identities support the structural proof. Independent exact
coefficient elimination certifies the two closed-point normal families,
including every zero parameter. The fixed slice is not asserted reduced.
No scratch inputs, cached matrices, or finite-field upper ranks are used.
"""
import argparse
import sympy as s

import check_product_doubleline_regular as regular
import check_product_doubleline_log_general as general
from check_product_doubleline_highest_proportional import move

base, engine = regular.base, regular.engine
a, b, c, d = base.coords
x = base.xs
comm, field = general.comm, general.field
wedge, lie = general.wedge, general.lie
alpha, u, v, r, q, X, Y, Z = s.symbols('alpha u v r q X Y Z')
PARAMETERS = (alpha, u, v, r, q, X, Y, Z)


def universal_equations():
    C, D, H, P, K, L = [general.generic(name)[0]
                         for name in ('C', 'D', 'H', 'P', 'K', 'L')]
    N = base.E(1, 0)
    U = b*N+a*D+a*a*K+a*b*L
    V = C+b*H+a*P+a*b*K+b*b*L
    pi = regular.pi_matrix(U, V, base.B)
    flat = (b*(-N-comm(N, C))-b*b*comm(N, H)-b**3*comm(N, L)
            +a*(H-comm(D, C))
            +a*a*(2*K-comm(D, P)-comm(K, C))
            +a*b*(2*L-comm(N, P)-comm(D, H)-comm(L, C))
            -a**3*comm(K, P)
            -a*a*b*(comm(D, K)+comm(K, H)+comm(L, P))
            -a*b*b*(comm(N, K)+comm(D, L)+comm(L, H)))
    cc, dd, hh, pp, kk, ll, nn = map(field, (C, D, H, P, K, L, N))
    q0 = wedge(cc, nn)
    qN = lie(nn, base.B)+wedge(nn, dd-hh)
    qD = lie(dd, base.B)+wedge(pp, nn)+wedge(cc, ll)
    qK = lie(kk, base.B)+wedge(dd, kk)+wedge(pp, ll)
    qL = lie(ll, base.B)+wedge(nn, kk)+wedge(hh, ll)
    qC = lie(cc, base.B)+wedge(cc, hh)
    qP = lie(pp, base.B)+wedge(dd-hh, pp)+wedge(cc, kk)
    qH = lie(hh, base.B)+wedge(nn, pp)+2*wedge(cc, ll)
    expected = list(field(flat))+[
        q0+b*qN+a*qD+a*a*qK+a*b*qL,
        qC+a*qP+b*qH+a*b*qK+b*b*qL]
    base.zero([f-g for f, g in zip(base.jacobi(pi), expected)])

    # Actual product projective transformations; the shear is universal
    # before imposing any nonlinear relation among the coefficients.
    p = s.symbols('p')
    moved = move(pi, [a, b+p*a, c, d], [a, b-p*a, c, d])
    Dn, Hn = D-p*N, H+p*N
    Pn, Kn = P+p*(D-H)-p*p*N, K-p*L
    normal = regular.pi_matrix(b*N+a*Dn+a*a*Kn+a*b*L,
                              C+b*Hn+a*Pn+a*b*Kn+b*b*L, base.B)
    base.zero(moved-normal)
    xi, eta = s.symbols('xi eta')
    target = s.Matrix([c+xi+eta*d, d])
    J = target.jacobian((c, d))
    inverse = {c: c-xi-eta*d}
    base.zero((J*s.Matrix([c+xi+eta*d, 0])).subs(inverse)-s.Matrix([c, 0]))
    base.zero(J*s.Matrix([1, 0])-s.Matrix([1, 0]))
    assert J.det() == 1
    print('Full Jacobi = nine matrix and eight pure identities; legal target '
          'normalization and universal source shear: PASS', flush=True)


def structural_identities():
    N = general.projective(p0=1)
    C = general.projective(p1=1)
    D = general.projective(p1=alpha, p2=q, p4=r, q0=u, q2=v)
    H = general.projective(p2=-q)
    Q = u+v*d+r*d*d
    B = -c*Q
    base.zero(comm(D, C)-H)
    base.zero(comm(H, N))
    base.zero([lie(field(D), B)+q*d*Q, lie(field(H), B)-q*d*Q])
    base.zero([s.diff(B, c)+Q, lie(field(C), B)])

    l0, l1, t0, t1 = s.symbols('l0 l1 t0 t1')
    L = general.projective(p0=l0, p2=l1, q0=t0, q2=t1)
    P = general.generic('P')[0]
    first = lie(field(D), B)+wedge(field(P), field(N))+wedge(field(C), field(L))
    second = lie(field(H), B)+wedge(field(N), field(P))+2*wedge(field(C), field(L))
    base.zero([first+second-3*c*(t0+t1*d)])

    ell = (q*u-X+q*(2*v-alpha)*d)/3
    L = general.projective(p0=(q*u-X)/3, p2=q*(2*v-alpha)/3)
    P = general.projective(p0=Y, p1=X, p2=Z, p4=-q*v, q2=-q*u)
    base.zero(comm(N, P)+comm(D, H)+comm(L, C)-2*L)
    # Pd=-q*d*Q is a projective coefficient precisely after q*r=0.
    base.zero([field(P)[1]+q*d*Q-q*r*d**3])
    K = general.generic('K')[0]
    qL = lie(field(L), B)+wedge(field(N), field(K))+wedge(field(H), field(L))
    base.zero([qL-(field(K)[1]-ell*Q)])

    # This identity uses Pd=-q*d*Q and Kd=ell*Q, as the proof does.
    # It is a polynomial identity before choosing Q nonzero or Q=0.
    pfield = s.Matrix([X*c+Y+Z*d-q*v*c*d, -q*d*Q])
    kfield = s.Matrix([0, ell*Q])
    qP = lie(pfield, B)+wedge(field(D-H), pfield)+wedge(field(C), kfield)
    base.zero([s.expand(qP).coeff(c, 0)+2*Q*(Y+Z*d+q*q*d*d)])
    ad = s.Matrix.hstack(*[s.Matrix(comm(C, T)).reshape(9, 1) for T in base.target])
    target = s.Matrix.hstack(*[s.Matrix(T).reshape(9, 1) for T in base.target])
    operator = target.gauss_jordan_solve(ad)[0]
    assert set(operator.eigenvals()) == {-1, 0, 1}

    # All flatness identities needed in the exceptional Q=0 branch.
    D = general.projective(p1=alpha, p2=q)
    H = general.projective(p2=-q)
    P = general.projective(p0=Y, p1=X, p2=Z)
    L = general.projective(p0=-X/3, p2=-alpha*q/3)
    k0, k1, k2 = s.symbols('k0 k1 k2')
    K = general.projective(p0=k0, p1=k1, p2=k2)
    base.zero(field(comm(N, K)+comm(D, L)+comm(L, H))
              -s.Matrix([-k1-alpha*X/3-alpha**2*q*d/3, 0]))
    base.zero(field(comm(D, P)+comm(K, C)-2*K)
              -s.Matrix([alpha*Y-3*k0-2*k1*c+(alpha*Z-q*X-3*k2)*d, 0]))
    K = general.projective(p0=alpha*Y/3, p2=(alpha*Z-q*X)/3)
    L = general.projective(p0=-X/3)
    base.zero(field(comm(D, K)+comm(K, H)+comm(L, P))
              -s.Matrix([(alpha**2*Y+X*X+(alpha**2*Z-alpha*q*X)*d)/3, 0]))
    print('Structural Q!=0 product and ad_C weights; all Q=0 exceptional '
          'coefficient identities: PASS', flush=True)


def families():
    Q = u+v*d+r*d*d
    return [
        general.six([a, b+a*c*(alpha+r*d), a*Q, c, 0, -c*Q]),
        general.six([a, b+a*q*d, 0, c-b*q*d+a*(Y+Z*d), 0, 0])]


def full_coefficient_elimination(show=False):
    rule = dict.fromkeys(x[16:24]+x[32:40], 0)
    rule[x[34]] = 1
    U, V, B = base.U.subs(rule), base.V.subs(rule), base.B
    assert U.subs(a, 0) == b*base.E(1, 0)
    variables = (U.free_symbols | V.free_symbols | B.free_symbols)-set(base.coords)
    assert len(variables) == 58
    equations = base.coeffs(base.jacobi(regular.pi_matrix(U, V, B)), base.coords)
    assert len(equations) == 166
    U, V, B, free, equations = regular.row_reduce(U, V, B, equations)
    assert (len(free), len(equations)) == (27, 51)
    base.zero(field(V.subs({a: 0, b: 0}))-s.Matrix([c+x[26]+x[28]*d, 0]))

    # The preceding legal target transformation and source shear justify
    # this complete normalized slice; every remaining coefficient is free.
    normal = {x[26]: 0, x[28]: 0, x[2]: 0}
    data = regular.row_reduce(U.subs(normal), V.subs(normal), B.subs(normal),
                              [s.expand(e.subs(normal)) for e in equations])
    assert (len(data[3]), len(data[4])) == (16, 38)
    U, V, B, free, equations = regular.polynomial_eliminate(*data)
    assert (len(free), len(equations)) == (8, 29)
    assert free == [x[0], x[1], x[3], x[4], x[42], x[44], x[58], x[7]]
    # Replace the constant L coefficient by X; this is a triangular
    # polynomial change with constant nonzero diagonal, without localization.
    rename = {x[0]: alpha, x[1]: v, x[3]: u, x[4]: q,
              x[42]: Y, x[44]: Z, x[58]: (q*u-X)/3, x[7]: r}
    U, V, B = [M.subs(rename, simultaneous=True) for M in (U, V, B)]
    equations = [s.expand(e.subs(rename, simultaneous=True)) for e in equations]
    necessary = [q*r, u*Y, u*(2*X+q*u), v*X+alpha*q*u,
        v*Y+u*Z, r*Z+q*q*v, r*Y+v*Z+q*q*u,
        2*alpha*X-v*X-5*alpha*q*u+7*q*u*v,
        8*r*X+q*alpha**2+4*alpha*q*v-2*q*r*u,
        X*X-2*q*u*X+alpha**2*Y-2*alpha*u*Z+2*q*q*u*u-2*r*u*Y,
        alpha**2*Z-2*r*u*Z+alpha*q*q*u-q*q*u*v+4*alpha*r*Y-3*q*v*X]
    ideal = s.groebner(equations, *PARAMETERS, order='grevlex', domain=s.QQ)
    assert all(ideal.reduce(f)[1] == 0 for f in necessary)
    pi = regular.pi_matrix(U, V, B)
    for at, expected in zip(
            [{q: 0, X: 0, Y: 0, Z: 0}, {alpha: 0, u: 0, v: 0, r: 0, X: 0}],
            families()):
        base.zero(pi.subs(at)-expected)
        base.zero([e.subs(at) for e in equations])
        base.zero(U.diff(a, 2).subs(at))
        base.zero(U.diff(a, b).subs(at))
    if show:
        print('Retained original coefficients:', free, flush=True)
        print('Residual variables:', PARAMETERS, flush=True)
        print('Eleven exact ideal consequences:', necessary, flush=True)
    print('All 58 coefficients: 166 equations -> 27/51 -> normalized16/38 '
          '-> 8/29; exact ideal consequences and both exhaustive normal '
          'families, K=L=0: PASS', flush=True)


def universal_families():
    for i, pi in enumerate(families(), start=1):
        base.zero(base.jacobi(pi))
        general.globality(pi, PARAMETERS)
        pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
        base.zero([pf])
        assert pi[0, 1] == a
        print(f'Family {i}: universal full Jacobi/globality, Pfaffian zero '
              'and nonzero first pure coefficient: PASS', flush=True)


def main(show=False):
    universal_equations()
    structural_identities()
    full_coefficient_elimination(show)
    universal_families()
    print('All bE10 completions have generic Poisson rank two; existing '
          'rank-two membership applies to every closed point: PASS', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
