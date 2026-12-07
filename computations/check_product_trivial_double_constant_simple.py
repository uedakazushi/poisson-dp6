"""Trivial double-line residual: constant simple row and moving repeated row.

2026-12-07 / v0.32. Python 3 + SymPy, exact QQ arithmetic.
For each of the eight geometric representatives on each source, all 64 mixed
coefficients and the residue parameter are retained.  No spectral projector
or nonvanishing of a primitive row on the conic is assumed.
"""
import sympy as s
import check_product_order_two_pencil_tangent as base
import check_product_order_two_linear_double as old

a, b, c, d = base.coords
r = s.symbols('r')
alpha, beta = -(1+r)/3, (2*r-1)/3
ell = s.Matrix([[1, 0, 0]])
Y = s.Matrix([1, c, d])
bs = s.symbols('B0:6')
mons = (1, c, d, c*c, c*d, d*d)
B = sum(co*mo for co, mo in zip(bs, mons))
lam, inv = s.symbols('lambda inverse')


REPRESENTATIVES = {
    'secant': [(0, 1, a), (b, 1, a), (0, 1, a+b), (a-b, 1, a+b),
               (0, a-1, b-1), (1, a-1, b-1), (a, 1, 0), (a+b, 1, 0)],
    'tangent': [(0, 1, a), (b, 1, a), (0, 1, b), (a, 1, b),
                (0, a, b), (1, a, b), (a, 1, 0), (b, 1, 0)]}


def zero(expressions):
    assert all(s.cancel(q) == 0 for q in expressions)


def scalar_rows(f, m):
    equations = base.coeffs(list(ell*base.V-beta*f.diff(a)*ell)
        + list(ell*base.U+beta*f.diff(b)*ell)
        + list(m*base.V-f*m.diff(a)-alpha*f.diff(a)*m)
        + list(m*base.U+f*m.diff(b)+alpha*f.diff(b)*m))
    return s.linsolve(equations, list(base.xs)+[r])


def exhaust_representatives():
    for source, rows in REPRESENTATIVES.items():
        f = a*b-1 if source == 'secant' else b-a*a
        for index, row in enumerate(rows):
            m = s.Matrix([row])
            solutions = scalar_rows(f, m)
            if index in (2, 3):
                assert solutions == s.EmptySet
                print(source, index, ': full scalar-row system inconsistent: PASS')
                continue
            solution = next(iter(solutions))
            if index in (6, 7):
                assert solution[-1] == s.Rational(1, 2)
                print(source, index, ': full scalar-row system forces r=1/2, not integral: PASS')
                continue
            assert solution[-1] == (s.Integer(0) if index == 5 else r)
            free = sorted(set().union(*(q.free_symbols for q in solution)), key=str)
            assert len(free) == (3 if index == 5 else 4)
            rule = dict(zip(list(base.xs)+[r], solution))
            U = base.U.subs(rule, simultaneous=True).applyfunc(s.expand)
            V = base.V.subs(rule, simultaneous=True).applyfunc(s.expand)
            flat = base.coeffs(f*(U.diff(a)+V.diff(b))-f.diff(a)*U-f.diff(b)*V+V*U-U*V)
            residual = f*B-s.det(s.Matrix.hstack(Y, U*Y, V*Y))-lam*(m*Y)[0]**2
            equations = flat+base.coeffs([residual], base.coords)+[inv*lam-1]
            variables = [inv]+list(bs)+free+[lam]
            actual = base.gb(equations, variables)
            if source == 'secant' or index in (4, 5):
                assert list(actual) == [1]
                print(source, index, ': complete flatness/Pfaffian ideal is the unit ideal: PASS')
                continue
            if index == 0:
                expected = [inv*lam-1, bs[0], bs[1], bs[2], bs[3], bs[4],
                            bs[5]-lam-1, base.xs[19], base.xs[42], base.xs[50], lam+r]
                assert list(actual) == list(base.gb(expected, variables))
                print(source, index, ': exact full ideal gives the one-parameter family, r nonzero: PASS')
            else:
                assert index == 1
                expected = [inv+s.Rational(2, 3), bs[0], bs[1]-2, bs[2], bs[3], bs[4],
                            bs[5]+s.Rational(1, 2), base.xs[19], base.xs[42], base.xs[50],
                            r-s.Rational(3, 2), lam+s.Rational(3, 2)]
                assert list(actual) == list(base.gb(expected, variables))
                print(source, index, ': exact full ideal forces r=3/2, not integral: PASS')


def normal_family():
    f = b-a*a
    u = s.Matrix([r*c+a*d, (r-1)*d])
    v = s.Matrix([(2*r-1)*a*c+b*d, c+(2*r-1)*a*d])
    pure = (1-r)*d*d
    pi = old.biv(u, v, pure, f)
    zero(base.jacobi(pi))
    assert s.expand(old.pf(pi)+r*(c+a*d)**2) == 0
    U, V = old.lift(u), old.lift(v)
    m = s.Matrix([[0, 1, a]])
    zero(ell*V-beta*f.diff(a)*ell)
    zero(ell*U+beta*f.diff(b)*ell)
    zero(m*V-f*m.diff(a)-alpha*f.diff(a)*m)
    zero(m*U+f*m.diff(b)+alpha*f.diff(b)*m)
    # The affine connection is a rational gauge for every integer r.
    M = s.Matrix([[a, b], [1, a]])
    U1, V1 = u.jacobian((c, d)), v.jacobian((c, d))
    assert s.expand(M.det()+f) == 0
    zero(f*M.inv()*M.diff(a)-r*f.diff(a)*s.eye(2)-V1)
    zero(f*M.inv()*M.diff(b)-r*f.diff(b)*s.eye(2)+U1)
    pole = (V1-2*a*U1).subs(b, a*a)
    assert pole[1, 0] == 1
    zero(pole*pole)
    print('Universal Jacobi/Pfaffian, both scalar rows, rational integer gauge and nonlog pole: PASS')

    # This is the target swap of the already constructed determinant family,
    # with its parameter s=-r.  Its polynomial dependence extends D_x
    # membership from the known dense parameter set to all complex r.
    t = s.symbols('s')
    determinant_family = old.biv(s.Matrix([-(t+1)*c, a*c-t*d]),
        s.Matrix([-(2*t+1)*a*c+d, b*c-(2*t+1)*a*d]), -(t+1)*c*c, f)
    swapped = old.push(determinant_family.subs(t, -r), [a, b, d, c], {a:a, b:b, c:d, d:c})
    zero(swapped-pi)
    print('Exact target swap to the existing tangent determinant family in D_x: PASS')


def main():
    exhaust_representatives()
    normal_family()
    print('PASS: secant constant-simple moving-double input is empty; tangent input is rho_r in D_x, r in Z minus {0}.')


if __name__ == '__main__':
    main()
