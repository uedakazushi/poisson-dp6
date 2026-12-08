"""Complete closed-point reduction for K=dd, L=0, P=c*dc.

2026-12-08 / v0.48. Python 3 + SymPy; exact arithmetic over QQ.
All 34 coefficients (D,C,H in sl3 and the ten coefficients of B) are
retained before an affine linear reduction.  The three closed-point
families are exhaustive, but their union is not identified with the
possibly nonreduced fixed slice.  Two additional families are assigned
by legal global transformations and closedness.  The h=1 branch of the
old five-parameter family is assigned to C_conc by two explicit Poisson
pencils and exact global projective transformations.  Its h=-1,-2 branches
are assigned in check_product_doubleline_highest_mixed_double.py.
"""
import sympy as s
import check_product_doubleline_log_general as g
from check_product_doubleline_highest_structure import flat, pure

base, regular = g.base, g.regular
a, b, c, d = base.coords
K, L, P = base.E(2, 0), s.zeros(3), g.projective(p1=1)


def normalize_semisimple_P():
    alpha, lam, gamma, delta = s.symbols('alpha lam gamma delta')
    oldP = s.Matrix([alpha+lam*c, gamma+delta*c])
    oldK = s.Matrix([0, 1])
    change = s.Matrix([c+alpha/lam, d-delta*c/lam]).jacobian((c, d))
    moved = (change*oldP).subs(c, c-alpha/lam)
    vertical = gamma-alpha*delta/lam
    base.zero([s.cancel(x) for x in moved-s.Matrix([lam*c, vertical])])
    base.zero(change*oldK-oldK)
    # b'=b+vertical subtracts vertical*K from P. Then a'=lam*a and
    # target d'=lam*d restore K and turn lam*c*dc into c*dc.
    target_scale = s.diag(1, lam)
    base.zero(target_scale*oldK/lam-oldK)
    base.zero(target_scale*(moved-vertical*oldK)/lam-s.Matrix([c, 0]))
    print('All semisimple centralizing P: legal target change, source translation, and scaling: PASS', flush=True)


def full_linear_slice():
    C0, cs = g.generic('C')
    D0, ds = g.generic('D')
    H0, hs = g.generic('H')
    FF = flat(C0, D0, H0, P, K, L)
    QQ = pure(C0, D0, H0, P, K, L, base.B)
    equations = list(FF[1])+list(FF[4])+base.coeffs([QQ[1], QQ[4]], (c, d))
    variables = tuple(cs)+tuple(ds)+tuple(hs)+tuple(base.bs)
    M, rhs = s.linear_eq_to_matrix(equations, variables)
    parameters = s.symbols('f0 f1 f2 f3 f4 f5 r0 r2 s0 s1 t0 t1 q0 q1')
    f0, f1, f2, f3, f4, f5, r0, r2, s0, s1, t0, t1, q0, q1 = parameters
    B = f0+f1*c+f2*d+f3*c*c+f4*c*d+f5*c*d*d
    D = g.projective(p0=-f2, p1=-f4, p4=-2*f5,
                    q0=r0, q1=t1-f3, q2=r2)
    S = g.projective(p0=s0, p1=s1, q0=t0, q1=t1)
    H = D-S
    C = g.projective(p0=f0, p1=t0, p2=f2, p3=t1-f3,
                    q0=q0, q1=q1, q2=-2)
    vector = s.Matrix(g.coefficients(C)+g.coefficients(D)+g.coefficients(H)
                      +[s.Poly(B, c, d).coeff_monomial(base.B.diff(v)) for v in base.bs])
    columns = vector.jacobian(parameters)
    assert M.rank() == 20 and columns.rank() == 14 and len(variables) == 34
    base.zero(M*columns)
    base.zero(M*vector-rhs)
    print('All 34 coefficients: complete rank-20 affine linear system and 14-parameter slice: PASS', flush=True)
    return C, D, H, B, parameters


def residual_reduction(data):
    C, D, H, B, parameters = data
    f0, f1, f2, f3, f4, f5, r0, r2, s0, s1, t0, t1, q0, q1 = parameters
    F1 = flat(C, D, H, P, K, L)[0]
    base.zero([F1[0, 2]+6*f5])
    x, y, t, h, z, beta, u, v = s.symbols('x y t h z beta u v')
    first_rule = {f5: 0, f2: x, f4: y, r0: h, q0: u, q1: v,
                  f0: z, f1: beta, t1: f3+t}
    partial = F1.subs(first_rule, simultaneous=True)
    # These identities certify necessity of every constant-pivot elimination,
    # not just that the resulting eight-parameter substitution is sufficient.
    base.zero([2*partial[0, 0]+partial[1, 1]-(r2-2*x*t),
               partial[1, 1]-partial[0, 0]-(s1+x*t+y),
               partial[1, 0]-(s0+x*(t0-h+1)-y*z),
               partial[2, 0]-(h+r2*u+t*z+t0+v*x),
               partial[2, 1]-(f3-h*t+r2*v+t*t0+2*t+v*y)])
    theta = -h-z*t-x*v-2*x*t*u
    phi = 2*(h-1)*t+(z+2*x*u)*t*t-x*v*t-y*v
    rule = {f5: 0, f2: x, f4: y, r0: h, q0: u, q1: v, f0: z, f1: beta,
            r2: 2*x*t, s1: -x*t-y, s0: z*y+x*(h-theta-1),
            t0: theta, f3: phi, t1: phi+t}
    C, D, H = [M.subs(rule, simultaneous=True).applyfunc(s.expand) for M in (C, D, H)]
    B = s.expand(B.subs(rule, simultaneous=True))
    FF = flat(C, D, H, P, K, L)
    QQ = pure(C, D, H, P, K, L, B)
    base.zero(FF[0]-s.Matrix([[0, -y*t, 0], [0, 0, -x*(y+2*x*t)], [0, 0, 0]]))
    base.zero([s.Poly(QQ[3], c, d).coeff_monomial(c**3)+2*phi*t])
    for matrix in (FF[1], FF[3], FF[4], FF[5]):
        base.zero(matrix)
    base.zero([QQ[1], QQ[2], QQ[4]])
    equations = list(FF[0])+list(FF[2])+base.coeffs(QQ, (c, d))
    equations = [s.factor(F) for F in equations if F != 0]
    print('Six constant-coefficient eliminations: exact eight-parameter residual system and two key products: PASS', flush=True)

    # A closed point with t != 0 has y=0 and x^2=0, hence x=y=0.
    # The following first ideal is NOT replaced by its radical.
    eI = [s.expand(F.subs({x: 0, y: 0})) for F in equations]
    idealI = [beta-h*h, z*(h+1)*(h+2), t*(h-1)*(h-2), t*t*(h-1), t*z]
    g.same_ideal(eI, idealI, (beta, h, z, t, u, v))
    GI = s.groebner(idealI, beta, h, z, t, u, v, domain=s.QQ)
    assert GI.reduce((t*(h-1))**2)[1] == 0
    assert GI.reduce(t*(h-1))[1] != 0

    inv = s.symbols('inv')
    eII = [s.expand(F.subs({x: 0, t: 0})) for F in equations]+[inv*y-1]
    g.same_ideal(eII, [z, h, v, 2*beta+y*u, inv*y-1], (beta, z, h, v, inv, y, u))
    kap = 2*h+x*v
    eIII = [s.expand(F.subs({y: 0, t: 0})) for F in equations]+[inv*x-1]
    g.same_ideal(eIII, [beta-h, (h-1)*kap, (kap+1)*(2*z+x*u), inv*x-1],
                 (beta, h, v, z, u, inv, x))
    print('All three closed-point strata: exact restricted/localized ideals; nonzero square-zero class retained: PASS', flush=True)


def displayed_families():
    h, t, z, u, v = s.symbols('h t z u v')
    D1 = g.projective(q0=h, q1=t)
    H1 = g.projective(q0=2*h)
    C1 = g.projective(p0=z, p1=-h, p3=t, q0=u, q1=v, q2=-2)
    B1 = z+h*h*c
    pi1 = regular.pi_matrix(a*D1+a*a*K, C1+b*H1+a*P+a*b*K, B1)
    g.same_ideal(base.coeffs(base.jacobi(pi1), base.coords),
                 [t*(h-1), t*z, z*(h+1)*(h+2)], (h, t, z, u, v))
    g.globality(pi1, (h, t, z, u, v))

    y = s.symbols('y')
    D2 = g.projective(p1=-y)
    C2 = g.projective(q0=u, q2=-2)
    B2 = y*c*(d-u/2)
    pi2 = regular.pi_matrix(a*D2+a*a*K, C2+a*P+a*b*K, B2)
    base.zero(base.jacobi(pi2))
    g.globality(pi2, (y, u))
    change_map = s.Matrix([a, b+a/y, c, d-u/2])
    change = change_map.jacobian(base.coords)
    moved = (change*pi2*change.T).subs({b: b-a/y, d: d+u/2}, simultaneous=True)
    normal2 = regular.pi_matrix(a*D2+a*a*K, g.projective(q2=-2)+a*b*K, y*c*d)
    base.zero([s.factor(F) for F in moved-normal2])

    k, w = s.symbols('k w')
    D3 = g.projective(p0=-1, q0=h)
    H3 = g.projective(p0=-k, q0=k)
    C3 = g.projective(p1=h-k, p2=1, q0=w, q1=k-2*h, q2=-2)
    B3 = h*c+d
    pi3 = regular.pi_matrix(a*D3+a*a*K, C3+b*H3+a*P+a*b*K, B3)
    expected3 = [(h-1)*k, (k+1)*w]
    g.same_ideal(base.coeffs(base.jacobi(pi3), base.coords), expected3, (h, k, w))
    g.globality(pi3, (h, k, w))
    # Before the normalization x!=0, c'=c/x and d'=d+z/x restore this family.
    x, z0, q0 = s.symbols('x z0 q0')
    oldD = g.projective(p0=-x, q0=h)
    oldH = g.projective(p0=-x*k, q0=k)
    oldC = g.projective(p0=z0, p1=h-k, p2=x, q0=q0, q1=(k-2*h)/x, q2=-2)
    oldpi = regular.pi_matrix(a*oldD+a*a*K, oldC+b*oldH+a*P+a*b*K, z0+h*c+x*d)
    target_map = s.Matrix([a, b, c/x, d+z0/x])
    Jtarget = target_map.jacobian(base.coords)
    normalized = (Jtarget*oldpi*Jtarget.T).subs({c: x*c, d: d-z0/x}, simultaneous=True)
    base.zero([s.factor(F) for F in normalized-pi3.subs(w, q0+2*z0/x)])

    change_map = s.Matrix([h*c+d, -c, a, b])
    change = change_map.jacobian(base.coords)
    moved = (change*pi3*change.T).subs({a: c, b: d, c: -b, d: a+h*b}, simultaneous=True)
    normal3 = g.six([a, -c*c, (2-h)*a+h*b*c-c*d-w,
                     -c, a+(k-c)*b-k*d, c])
    correction = g.six([0, 0, k*(h-1)*(d-b), 0, 0, 0])
    base.zero(moved-normal3-correction)
    boundary = base.E(0, 1)+h*b*base.E(2, 1)-w*base.E(2, 0)
    base.zero(g.field(boundary)-s.Matrix([-c*c, h*b*c-c*d-w]))
    base.zero(boundary*boundary+w*base.E(2, 1))
    base.zero(boundary**3)
    base.zero(base.jacobi(pi3.subs({k: 0, w: 0})))
    print('Three global families: exact residual ideals, legal normalizations, and regular/common-kernel boundary maps: PASS', flush=True)


def first_family_membership():
    h, t, z, u, v, e, r, eps = s.symbols('h t z u v e r eps')
    old = g.six([a, 0, a*(a+h+t*c), z+(a-h)*c+t*c*c,
                 u+v*c-2*d+t*c*d+b*(a+2*h), z+h*h*c])
    # t=z=0 reduces to the already exhaustive highest-zero input for h!=0.
    exchange = s.Matrix([c, d, a, b]).jacobian(base.coords)
    moved = (exchange*old.subs({t: 0, z: 0})*exchange.T/(h*h)).subs(
        {a: c, b: d, c: a, d: b}, simultaneous=True)
    D0 = g.projective(q0=1/h, q1=-1/(h*h))
    H0 = g.projective(q0=2/(h*h))
    P0 = g.projective(q0=-v/(h*h))
    C0 = g.projective(p1=-1/h, p3=-1/(h*h), q0=-u/(h*h), q2=-2/h)
    zero_highest = regular.pi_matrix(a*D0, C0+b*H0+a*P0, c/(h*h))
    base.zero([s.factor(F) for F in moved-zero_highest])

    # The entire h=1 branch is irreducible. Its dense open t(2v+ut)!=0
    # normalizes to the following e=0 member of a global Poisson pencil.
    pi = g.six([a+e*a**3, 0, a*(1+a+c-e*a*c), c*(-1+a+c+e*a*c),
                b*(2+a-e*a*c)+d*(-2+c+e*a*c)+c, c+e*c**3])
    base.zero(base.jacobi(pi))
    g.globality(pi, (e,))
    pf = pi[0, 1]*pi[2, 3]+pi[0, 3]*pi[1, 2]
    base.zero([pf-(1+e)*a*c*(a+c)**2])
    lam = 2*t/(2*v+u*t)
    J = s.Matrix([a, lam*b, t*c, lam*(d-u/2)]).jacobian(base.coords)
    moved = (J*old.subs({h: 1, z: 0})*J.T/lam).subs(
        {b: b/lam, c: c/t, d: d/lam+u/2}, simultaneous=True)
    base.zero([s.factor(F) for F in moved-pi.subs(e, 0)])

    # For e=-1/r^2, simultaneous inversion normalizes both pure cubics.
    J = s.Matrix([r/a, r*b/a, r/c, r*d/c]).jacobian(base.coords)
    moved = (J*pi.subs(e, -1/r**2)*J.T).subs(
        {a: r/a, b: b/a, c: r/c, d: d/c}, simultaneous=True)
    rho = g.six([1-a*a, 0, -a*c-r*(a+c)-1, a*c-r*(a+c)+1,
                 b*(c-r)-d*(a+r)+r*a, 1-c*c])
    base.zero([s.factor(F) for F in moved-rho])

    q = s.symbols('q')
    conc = g.six([1-a*a, -(a+c)**2, -(a+c)*(b+d)-a*c-1,
                  -(a+c)*(b+d)+a*c+1,
                  -(b+d)**2+h*(a*d-b*c)+h+1+q*(b+d-c), 1-c*c])
    H = r*r/(r*r-1)
    J = s.Matrix([a, (b-r)/eps-r*H, c, d/eps+r]).jacobian(base.coords)
    moved = (eps*J*conc.subs({h: -1+eps*H, q: r})*J.T).subs(
        {b: r+eps*(b+r*H), d: eps*(d-r)}, simultaneous=True)
    S = b+d+r*H-r
    delta = g.six([0, -(a+c)**2, -(a+c)*S, -(a+c)*S,
                   -S*S+H*(a*(d-r)-(b+r*H)*c), 0])
    base.zero([s.factor(F) for F in moved-rho-eps*delta])
    base.zero([s.factor(F) for F in base.jacobi(rho+eps*delta)])
    print('First family: t=z=0 highest-zero reduction and complete h=1 membership in C_conc via two global pencils: PASS', flush=True)


def main():
    normalize_semisimple_P()
    data = full_linear_slice()
    residual_reduction(data)
    displayed_families()
    first_family_membership()


if __name__ == '__main__':
    main()
