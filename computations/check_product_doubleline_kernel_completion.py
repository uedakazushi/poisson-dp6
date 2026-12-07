"""All common-kernel double-line completions and one 18-dimensional component.

2026-12-08 / v0.40. Python 3 + SymPy. No scratch inputs are needed.
The complete 64+10 coefficient system is reduced with rational pivots.
The five-family exhaustion concerns closed points; no radical/scheme
identification is inferred from replacing square-zero coefficients by zero.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_regular as regular
import check_product_doubleline_minimal as minimal

base, engine = regular.base, regular.engine
a, b, c, d = base.coords
x = base.xs
alpha, p, q, rho, sigma, h, z, w, t = s.symbols('alpha p q rho sigma h z w t')


def simplify_chart(U, V, B, equations, rule=None, invert=None):
    rule = rule or {}
    U, V = U.subs(rule, simultaneous=True), V.subs(rule, simultaneous=True)
    B = B.subs(rule, simultaneous=True)
    equations = [s.expand(e.subs(rule, simultaneous=True)) for e in equations]
    if invert is not None:
        # Only the named branch parameter is inverted; all other special
        # values remain. Dividing an invertible factor preserves the ideal.
        cleaned = []
        for e in equations:
            if not e:
                continue
            while e.subs(invert, 0) == 0:
                e = s.cancel(e/invert)
            cleaned.append(e)
        equations = cleaned
    U, V, B, free, equations = regular.row_reduce(U, V, B, equations)
    return regular.polynomial_eliminate(U, V, B, free, equations)


def common_kernel_chart():
    rule = dict.fromkeys(x[16:24]+x[32:40], 0)
    rule.update({x[18]: 1, x[35]: 1})
    U, V, B = base.U.subs(rule), base.V.subs(rule), base.B
    assert U.subs(a, 0) == base.E(1, 0)+b*base.E(2, 0)
    equations = base.coeffs(base.jacobi(regular.pi_matrix(U, V, B)), base.coords)
    assert len(equations) == 174
    U, V, B, free, equations = regular.row_reduce(U, V, B, equations)
    assert len(free) == 29 and len(equations) == 67
    U, V, B, free, equations = regular.polynomial_eliminate(U, V, B, free, equations)
    assert len(free) == 16 and len(equations) == 54
    for consequence in [x[56]**2, (x[25]-1)*(x[5]-1),
                        (9*(x[5]-1)**2*x[8]**2+8*x[5]*x[56])/4]:
        assert any(s.cancel(e/consequence).is_Rational for e in equations)
    # Closed points: m56=0 and either (m25,m8)=(1,0) or m5=1.
    print('Full 64+10 coefficients: 174 equations -> 29/67 -> 16/54; '
          'closed-point two-branch cover: PASS', flush=True)
    return U, V, B, free, equations


def five_families():
    E10, E20, E21 = base.E(1, 0), base.E(2, 0), base.E(2, 1)
    H0 = s.diag(-2, 1, 1)/3
    Hh = s.diag(-h-1, 2-h, 2*h-1)/3
    k = p+alpha
    # The old I family is imported only as a displayed normal form, never
    # assumed to exhaust the initial coefficient system.
    I = minimal.family().subs({minimal.alpha: alpha, minimal.p: p,
                              minimal.q: q, minimal.r: rho, minimal.sigma: sigma})
    beta = (q+3*p+alpha)/3
    ss = rho*w-q*q/9+q*p/3+q*alpha/9+p*alpha/3+2*alpha*alpha/9
    U1 = (1+w*a)*E10+(b+alpha*a+w*a*b-beta*w*a*a)*E20-3*a*E21
    V1 = H0+(p-w*b+2*beta*w*a)*E10
    V1 += (rho+q*b+w*b*b-beta*w*a*b+a*(2*ss-q*p+p*p+p*alpha-2*rho*w))*E20
    V1 -= 3*beta*a*E21
    C1 = regular.pi_matrix(U1, V1, ss+c*c-k*c+w*d)
    U2 = (1+w*a)*E10+(b+alpha*a)*E20+a*E21
    V2 = s.diag(-1, 0, 1)+(p+w*(p-alpha)*a-w*b)*E10
    V2 += (rho-alpha*b+a*(p*p+2*p*alpha-3*alpha*alpha)/4)*E20
    V2 += ((p-alpha)*a-b)*E21
    C2 = regular.pi_matrix(U2, V2, -(c+k/2)**2+2*w*d+w*rho)
    U0 = E10+(b+alpha*a)*E20+a*E21
    V0 = Hh+p*E10+(a*((h+1)*sigma-q*p+p*p+p*alpha)+b*q+rho)*E20
    V0 += (a*(-q-h*alpha+p)+(1-h)*b)*E21
    S0 = regular.pi_matrix(U0, V0, sigma-c*c-k*c)
    row = s.Matrix([[k*z/2, z, 0]])
    column = s.Matrix([-z, k*z/2, (alpha-p)/2])
    M6, M7 = column*row, s.Matrix([0, 0, 1])*row
    M0 = s.Matrix([[-z, 0, 0], [k*z, z, 0], [alpha, 1, 0]])
    M1 = s.Matrix([[0, 0, 0], [k*z/2, z, 0], [q, 1-h, -z]])
    M3 = Hh+p*E10+rho*E20-z*base.E(1, 2)
    M5 = s.Matrix([
        [-z*(2*q+h*k+p-3*alpha)/6, 0, z*z],
        [z*(p*p-alpha*alpha)/4, z*(-2*q-h*k+2*p)/6, -k*z*z/2],
        [-q*p+k*(3*p-alpha-h*k)/4+rho*k*z/2,
         -q-h*alpha+p+rho*z, z*(4*q+2*h*k-p-3*alpha)/6]])
    U = E10+b*E20+a*M0+a*a*M6+a*b*M7
    V = M3+b*M1+a*M5+a*b*M6+b*b*M7
    S1 = regular.pi_matrix(U, V, -(c+k/2)**2)
    return {'I': I, 'C1': C1, 'C2': C2, 'S0': S0, 'S1': S1}


def exhaustion(chart, families):
    U, V, B, free, equations = chart
    generic = simplify_chart(U, V, B, equations, {x[56]: 0, x[8]: 0, x[25]: 1})
    u, v, bb, ff, ee = generic
    assert len(ff) == 8 and len(ee) == 12
    gb = s.groebner(ee, *ff, domain=s.QQ, order='grevlex')
    for e in [(x[10]-x[59])*(x[10]+x[59]), x[59]*(x[10]+x[59]),
              x[59]**2*(x[5]+3)]:
        assert gb.reduce(e)[1] == 0
    special = simplify_chart(U, V, B, equations, {x[56]: 0, x[5]: 1})
    su, sv, sb, sf, se = special
    assert len(sf) == 9 and len(se) == 21
    sg = s.groebner(se, *sf, domain=s.QQ, order='grevlex')
    k = x[26]+x[3]
    for e in [x[59]*(x[2]-2*x[59])**2, x[8]*(x[2]-2*x[59])**2,
              x[8]*(2*x[2]-3*k*x[8]+2*x[59]),
              x[59]*(3*base.bs[0]*x[8]**2+2*x[2]*x[59]-x[59]**2),
              x[8]*(3*base.bs[0]*x[8]**2+2*x[2]*x[59]-x[59]**2)]:
        assert sg.reduce(e)[1] == 0
    zero_equations = [s.expand(e.subs({x[8]: 0, x[59]: 0})) for e in se]
    zero_free = [vv for vv in sf if vv not in (x[8], x[59])]
    zg = s.groebner(zero_equations, *zero_free, domain=s.QQ, order='grevlex')
    assert zg.reduce(x[2]**2*(x[25]-2))[1] == 0
    # If m8 or m59 is nonzero, the five displayed ideal consequences imply
    # m2=2*m59, m8!=0, 2*m59=k*m8, and B0=-k^2/4. Otherwise m2=0
    # or m25=2. These are closed-point implications, not ideal equalities.
    common = {x[3]: alpha, x[26]: p, x[11]: q, x[27]: rho,
              base.bs[0]: sigma, x[25]: h, x[8]: z}
    cases = [
        ('I', generic, {x[10]: 0, x[59]: 0}, None,
         {**common, x[5]: 2*minimal.lam-1}, 6),
        ('C1', generic, {x[5]: -3, x[10]: -x[59]}, x[59],
         {**common, x[59]: w}, 5),
        ('S0', special, {x[8]: 0, x[59]: 0, x[2]: 0}, None, common, 6),
        ('C2', special, {x[8]: 0, x[59]: 0, x[25]: 2}, x[2],
         {**common, x[2]: w}, 4),
        ('S1', special, {x[2]: k*x[8], x[59]: k*x[8]/2,
                         base.bs[0]: -k*k/4}, None, common, 6)]
    for name, data, rule, invert, rename, dimension in cases:
        u, v, bb, ff, ee = data
        u, v, bb, ff, ee = simplify_chart(u, v, bb, ee, rule, invert)
        assert len(ff) == dimension and not any(ee), (name, ff, ee)
        actual = regular.pi_matrix(u, v, bb).subs(rename, simultaneous=True)
        base.zero(actual-families[name])
        base.zero(base.jacobi(families[name]))
    print('All closed points: I(6), C1(5), C2(4), S0(6), S1(6); '
          'exact formulas and universal Jacobi, including all zero limits: PASS', flush=True)


def conc_family():
    R, L = 1+z*a*c, b*c-d
    values = [a*(1-t*z*z*a*a), R*R, R*(b+z*a*d)+a*c+t*z*a*a,
              c+z*R*L+t*z*a,
              q*(b-a*c+z*a*d)+(z*b*b+(1-h)*b)*c+(h-z*b)*d
              +a*z*z*d*L+t*a*(z*b+h+1), t-c*c]
    pi = s.zeros(4)
    for ij, value in zip(engine.PAIRS, values):
        pi[ij], pi[ij[::-1]] = value, -value
    return pi


def global_coefficients(pi, parameters):
    polys = {ij: s.Poly(s.expand(pi[ij]), *parameters) for ij in engine.PAIRS}
    monomials = set().union(*(set(P.monoms()) for P in polys.values()))
    for mon in monomials:
        matrix = s.zeros(4)
        for ij, poly in polys.items():
            matrix[ij], matrix[ij[::-1]] = poly.coeff_monomial(mon), -poly.coeff_monomial(mon)
        engine.coordinates(regular.dictionary(matrix))


def exact_rank(matrix, rank):
    assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank


def component_and_memberships(families, show=False):
    pi = conc_family()
    base.zero(base.jacobi(pi))
    global_coefficients(pi, (h, q, z, t))
    pf = s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])
    base.zero([pf+(1+z*a*c)**2*(q*(b-a*c+z*a*d)+h*(a*t-b*c+d))])
    rule = {h: 3, q: 0, z: 1, t: 1}
    point = regular.dictionary(pi.subs(rule))
    J = s.Matrix(engine.derivative_matrix(point))
    tangents = [regular.dictionary(pi.diff(v).subs(rule)) for v in (h, q, t)]
    D = s.Matrix(engine.parameter_matrix(point, tangents+[point]))
    assert J*D == s.zeros(J.rows, D.cols)
    for label, matrix, rank, minor in [('J', J, 66, 4), ('D', D, 18, 71)]:
        exact_rank(matrix, rank)
        assert all(e.is_Integer for e in matrix)
        certificate = engine.rank_certificate(matrix.tolist())
        assert certificate[0] == rank and certificate[3] == minor
        if show:
            print('C_conc', label, certificate, flush=True)
    mixed = s.Matrix(8, 8, engine.coordinates(point)[10:74])
    exact_rank(mixed, 8)
    # The two six-dimensional slice families have G x C* sweeps of
    # dimension <= 5+6+6=17; the following subfamilies attain this bound.
    base.zero(pi.subs(z, 0)-families['S0'].subs({alpha: 0, p: 0, rho: 0, sigma: t}))
    base.zero(pi.subs(t, 0)-families['S1'].subs({alpha: 0, p: 0, rho: 0}))
    for name, subfamily, at in [
            ('S0', pi.subs(z, 0), {h: 3, q: 0, t: 2}),
            ('S1', pi.subs({t: 0, z: 1}), {h: 3, q: 0})]:
        pt = regular.dictionary(subfamily.subs(at))
        directions = [regular.dictionary(subfamily.diff(v).subs(at)) for v in (h, q)]
        DD = s.Matrix(engine.parameter_matrix(pt, directions+[pt]))
        exact_rank(DD, 17)
        JJ = s.Matrix(engine.derivative_matrix(pt))
        assert JJ*DD == s.zeros(JJ.rows, DD.cols)
        if show:
            print(name, 'dense sweep', engine.rank_certificate(DD.tolist()), flush=True)
    # Factor exchange fixes a smooth point modulo a constant group action.
    transform = s.Matrix([1/a, b/a, c, d]).jacobian(base.coords)
    normal = (transform*pi.subs({z: 1, t: 1})*transform.T).subs(
        {a: 1/a, b: b/a}, simultaneous=True).applyfunc(s.cancel)
    expected_values = [1-a*a, -(a+c)**2, -(a+c)*(b+d)-a*c-1,
                       -(a+c)*(b+d)+a*c+1,
                       -(b+d)**2+h*(a*d-b*c)+h+1+q*(b+d-c), 1-c*c]
    base.zero([normal[ij]-v for ij, v in zip(engine.PAIRS, expected_values)])
    perm = s.zeros(4)
    for i, j in enumerate([2, 3, 0, 1]):
        perm[i, j] = 1
    swapped = (perm*normal*perm.T).subs({a: c, b: d, c: a, d: b}, simultaneous=True)
    signs = s.diag(-1, 1, -1, 1)
    restored = (-signs*swapped*signs).subs({a: -a, c: -c}, simultaneous=True)
    base.zero((restored-normal).subs(q, 0))
    print('C_conc: universal 4-parameter bridge, J66/D18, minors4/71, mixed8, '
          'rank4, S0/S1 dense sweep17, exchange-invariant smooth point: PASS', flush=True)


def main(show=False):
    families = five_families()
    exhaustion(common_kernel_chart(), families)
    component_and_memberships(families, show)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
