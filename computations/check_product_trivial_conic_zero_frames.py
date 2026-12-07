"""Exhaust the zero-exponent conic frame profile (u,k,m,n)=(1,2,0,0).

2026-12-07 / v0.30. Python 3 + SymPy. Exact degree enumeration,
all coefficients of two arbitrary quadratic translations, both normal forms,
and coordinate identifications with T_x and D_y^res. The k=3 profile is open.
"""
import itertools
import sympy as s

a, b, c, d = s.symbols('a b c d')
coords = (a, b, c, d)
f = a*b-1
y = s.symbols('y0:3')
Y = s.Matrix(y)


def zero(expressions):
    assert all(s.cancel(q) == 0 for q in expressions)


def bivector(U, V, B):
    pi = s.zeros(4)
    for ij, val in zip(itertools.combinations(range(4), 2), (f, *U, *V, B)):
        i, j = ij
        pi[i, j], pi[j, i] = val, -val
    return pi


def jacobi(pi):
    return [s.expand(sum(pi[i, r]*s.diff(pi[j, k], coords[r])
                         + pi[j, r]*s.diff(pi[k, i], coords[r])
                         + pi[k, r]*s.diff(pi[i, j], coords[r])
                         for r in range(4)))
            for i, j, k in itertools.combinations(range(4), 3)]


def pfaffian(pi):
    return s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])


def push(pi, forward, inverse):
    J = s.Matrix(forward).jacobian(coords)
    return (J*pi*J.T).applyfunc(
        lambda val: s.cancel(val.subs(dict(zip(coords, inverse)), simultaneous=True)))


def degree_enumeration():
    # The inputs here are exactly the proved necessary integer conditions.
    # For l=1 a repeated pair of degrees supports the left kernel on L.
    candidates = []
    for total in (2, 3):
        for dd in range(total+1):
            ee = total-dd
            if ee < 1:
                continue
            w = total-2
            vL = 3*ee-2
            assert vL != 2*w
            jj = vL if vL < 2*w else 2*w
            ll = 3*w-jj
            if ll < 0:
                continue
            for dp in range(4+ll-dd+1):
                dm = 4+ll-dd-dp
                if dp > dm:
                    continue
                ds = (dd, dp, dm)
                if any(ds[i]+ds[j] < 2 for i, j in itertools.combinations(range(3), 2)):
                    continue
                if vL < 2*w and len(set(ds)) != 1:
                    continue
                if ll and len(set(ds)) == 3:
                    continue
                if ll == 1 and len(set(ds)) == 2:
                    pair = next((i, j) for i, j in itertools.combinations(range(3), 2)
                                if ds[i] == ds[j])
                    if ds[pair[0]]+ds[pair[1]] < 3:
                        # This cross product is divisible by both C and L.
                        continue
                candidates.append((dd, ee, ll, ds))
    assert candidates == [(0, 2, 0, (0, 2, 2)), (1, 1, 0, (1, 1, 2)),
                          (1, 2, 1, (1, 2, 2)), (2, 1, 2, (2, 2, 2))]
    for dd, ee, ll, ds in candidates[1:]:
        assert 2*2+ll+sum(2-di for di in ds) == 6
    print('Every boundary degree distribution: exactly the constant row and three adjugate inputs: PASS')


def remaining_degree_enumeration():
    candidates = []
    for total in (2, 3):
        for dd in range(total+1):
            ee = total-dd
            w = total-2
            vL = 3*ee
            jj_values = ([vL] if vL < 2*w else [2*w] if vL > 2*w
                         else range(2*w, 3*w+1))
            for jj in jj_values:
                ll = 3*w-jj
                if ll < 0:
                    continue
                for dp in range(6+ll-dd+1):
                    dm = 6+ll-dd-dp
                    if dp > dm:
                        continue
                    ds = (dd, dp, dm)
                    if any(ds[i]+ds[j] < 2 for i, j in itertools.combinations(range(3), 2)):
                        continue
                    if vL < 2*w and len(set(ds)) != 1:
                        continue
                    if ll and len(set(ds)) == 3:
                        continue
                    if ll == 1 and len(set(ds)) == 2:
                        pair = next((i, j) for i, j in itertools.combinations(range(3), 2)
                                    if ds[i] == ds[j])
                        if ds[pair[0]]+ds[pair[1]] < 3:
                            continue
                    candidates.append((dd, ee, ll, ds))
    assert candidates == [
        (0, 2, 0, (0, 2, 4)), (0, 2, 0, (0, 3, 3)),
        (1, 1, 0, (1, 1, 4)), (1, 1, 0, (1, 2, 3)),
        (2, 0, 0, (2, 0, 4)), (2, 0, 0, (2, 1, 3)), (2, 0, 0, (2, 2, 2)),
        (1, 2, 1, (1, 3, 3)), (2, 1, 1, (2, 2, 3)), (3, 0, 3, (3, 3, 3))]
    assert sum(ee == 0 for dd, ee, ll, ds in candidates) == 4
    for dd, ee, ll, ds in candidates:
        assert sum(ds) == 6+ll
    print('Remaining k=3 input: exactly ten necessary degree distributions, with four constant conic metrics: PASS')


def full_quadratic_formula():
    pp = s.symbols('p0:6')
    qq = s.symbols('q0:6')
    mons = (1, a, b, a*a, a*b, b*b)
    P = sum(co*mo for co, mo in zip(pp, mons))
    Q = sum(co*mo for co, mo in zip(qq, mons))
    kap, hh = s.symbols('kappa h')
    R = s.Matrix([[1, 0, 0], [P, f, 0], [Q, 0, f]])
    U = s.Matrix([-a*c-s.diff(P, b), -a*d-s.diff(Q, b)])
    V = s.Matrix([b*c+s.diff(P, a), b*d+s.diff(Q, a)])
    for var, wanted, sign in ((a, V, 1), (b, U, -1)):
        O = R.inv()*R.diff(var)
        field = (O*Y).subs({y[0]: 1, y[1]: c, y[2]: d})
        zero([sign*f*(field[i]-field[0]*z)-wanted[i-1]
              for i, z in ((1, c), (2, d))])
    H = lambda z: a*s.diff(z, a)-b*s.diff(z, b)
    J = s.diff(P, a)*s.diff(Q, b)-s.diff(P, b)*s.diff(Q, a)
    S = (kap*(P+f*c)*(Q+f*d)+hh)/f**2
    wantedB = kap*c*d+(kap*Q-H(Q))*c/f+(kap*P+H(P))*d/f+(kap*P*Q+hh+f*J)/f**2
    zero([S+s.det(s.Matrix.hstack(U, V))/f-wantedB])
    weights = (0, 1, -1, 2, 0, -2)
    zero([H(mo)-wt*mo for mo, wt in zip(mons, weights)])
    # Once the two target translations remove multiples of f, the full
    # coefficient matrices are diagonal with entries kappa +/- weight.
    cP = s.Poly(s.expand(H(P)+kap*P), a, b)
    cQ = s.Poly(s.expand(H(Q)-kap*Q), a, b)
    zero([cP.coeff_monomial(mo)-(wt+kap)*co for mo, wt, co in zip(mons, weights, pp)])
    zero([cQ.coeff_monomial(mo)-(wt-kap)*co for mo, wt, co in zip(mons, weights, qq)])
    for val in (-2, -1, 1, 2):
        pfree = [mo for mo, wt in zip(mons, weights) if wt == -val]
        qfree = [mo for mo, wt in zip(mons, weights) if wt == val]
        assert len(pfree) == len(qfree) == 1
        assert s.expand(pfree[0]*qfree[0]-(a*b)**abs(val)) == 0
    print('All twelve quadratic coefficients: connection and B formula, complete nonzero weight spectrum +/-1,+/-2: PASS')


def normal_form(j, st, tt):
    U = (-a*c-j*tt*b**(j-1), -a*d)
    V = (b*c, b*d+j*st*a**(j-1))
    B = j*c*d-(2*st*tt if j == 2 else 0)
    return bivector(U, V, B)


def normal_form_checks():
    st, tt = s.symbols('s t', nonzero=True)
    for j in (1, 2):
        pi = normal_form(j, st, tt)
        zero(jacobi(pi))
        R = s.Matrix([[1, 0, 0], [tt*b**j, f, 0], [st*a**j, 0, f]])
        assert s.expand(R.det()-f*f) == 0
        F = y[0]*(j*y[1]*y[2]-j*st*tt*y[0]**2)
        horizontal = s.cancel(F.subs(dict(zip(y, R*Y)), simultaneous=True)/R.det())
        Phi = pfaffian(pi)
        qh = s.expand(sum(co*y[0]**(2-i-k)*y[1]**i*y[2]**k
                           for (i, k), co in s.Poly(Phi, c, d).terms()))
        zero([horizontal-y[0]*qh/f])
        Q = s.hessian(qh, y)/2
        assert s.cancel(Q.det()/f).free_symbols <= {st, tt}
        assert s.cancel(Q.det()/f) != 0
        assert s.cancel(Q.adjugate()[0, 0]/f**2) != 0
        assert s.cancel(Q.adjugate()[0, 0]/f**2).free_symbols <= {st, tt}
        # Non-logarithmic condition f_a U + f_b V is nonzero on C.
        U = s.Matrix([pi[0, 2], pi[0, 3]])
        V = s.Matrix([pi[1, 2], pi[1, 3]])
        assert any(s.cancel(q.subs(b, 1/a)) != 0 for q in b*U+a*V)
        normalized = push(pi, (a, b, c/tt, d/st), (a, b, tt*c, st*d))
        zero(normalized-normal_form(j, s.Integer(1), s.Integer(1)))
        if j == 1:
            tau = bivector((-a*c, 1-a*d), (1+b*c, b*d), -c*d)
            identified = push(normalized, (a, b, d, -c), (a, b, -d, c))
            zero(identified-tau)
        else:
            half = s.Rational(1, 2)
            block = bivector((a*c*half+d, -a*d*half),
                              (b*c*half, -c-b*d*half), (c*d-1)*half)
            swapped = push(block, (c, d, a, b), (c, d, a, b))
            zero(normalized-2*swapped)
        print(f'j={j}: universal Jacobi, exact conic profile, non-logarithmic frame, and component coordinate identity: PASS')


if __name__ == '__main__':
    degree_enumeration()
    remaining_degree_enumeration()
    full_quadratic_formula()
    normal_form_checks()
    print('PASS: all k=2, m=n=0 conic frames are exhausted; k=3 remains open.')
