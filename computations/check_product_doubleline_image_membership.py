"""Eight common-image boundary families: exact component memberships.

2026-12-08 / v0.41. Python 3 + SymPy, no scratch inputs.
O is obtained from the dual Casimir component by an explicit nilpotent
contraction. K and Kone0 enter the 17-dimensional B^triangle family.
Ktwo reduces to the positive regular-nilpotent branch J; Khalf has a
universal conic deformation. The Kone1 family is not classified here.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_image_completion as old
import check_product_casimir_components as casimir

regular, base, engine = old.regular, old.base, old.engine
a, b, c, d = base.coords
h, k, u, v, w, r, t = old.h, old.k, old.u, old.v, old.w, old.r, old.t


def matrix(obj):
    answer = s.zeros(4)
    for ij, polynomial in obj.items():
        value = sum(co*s.prod(x**n for x, n in zip(base.coords, mon))
                    for mon, co in polynomial.items())
        answer[ij], answer[ij[::-1]] = s.expand(value), -s.expand(value)
    return answer


def six(values):
    answer = s.zeros(4)
    for ij, value in zip(engine.PAIRS, values):
        answer[ij], answer[ij[::-1]] = value, -value
    return answer


def push(pi, forward, inverse):
    differential = s.Matrix(forward).jacobian(base.coords)
    return (differential*pi*differential.T).subs(
        dict(zip(base.coords, inverse)), simultaneous=True).applyfunc(s.cancel)


def open_family_membership():
    pure_casimir, D = engine.casimir_example()
    root_r = engine.sum_objects([
        (1, engine.wedge(D[2], D[6])),
        (1, engine.wedge(D[3], D[7])),
        (-1, engine.wedge(D[4], D[5]))])
    cartan = engine.wedge(D[0], D[1])
    J0, J1 = engine.wedge(D[0], D[3]), engine.wedge(D[1], D[3])
    E = engine.wedge(D[5], D[3])
    assert engine.lie_derivative(D[3], root_r) == engine.sum_objects([(-1, J0), (-2, J1)])
    assert engine.lie_derivative(D[3], cartan) == J0
    assert not engine.lie_derivative(D[3], engine.lie_derivative(D[3], root_r))
    assert not engine.lie_derivative(D[3], engine.lie_derivative(D[3], cartan))
    assert not engine.lie_derivative(D[3], pure_casimir)
    # The Weyl permutation 1<->2 on both factors conjugates standard_r to root_r.
    standard = matrix(casimir.standard_dual_family()[1])
    base.zero(push(standard, [b, a, d, c], [b, a, d, c])-matrix(root_r))
    assert not engine.jacobi(root_r)
    assert not engine.jacobi(cartan)
    assert not engine.jacobi_derivative(root_r, cartan)
    U, V, B = old.families()['O']
    pi = regular.pi_matrix(U, V, B)
    normalized = push(pi, [a, b, c+t+u*d, d], [a, b, c-t-u*d, d])
    rnew = r+(k-1)*u
    base.zero(normalized-matrix(engine.sum_objects([(1, pure_casimir), (1, J0), (k, J1), (rnew, E)])))
    jordanian = engine.sum_objects([(1, J0), (k, J1)])
    assert engine.lie_derivative(D[5], jordanian) == engine.sum_objects([(k-1, E)])
    assert not engine.lie_derivative(D[5], E)
    assert not engine.lie_derivative(D[5], pure_casimir)
    epsilon = s.Symbol('epsilon')
    R = engine.sum_objects([(-k/2, root_r), (1-k/2, cartan)])
    assert engine.lie_derivative(D[3], R) == jordanian
    contraction = matrix(engine.sum_objects([(1, pure_casimir), (1, jordanian), (epsilon, R)]))
    base.zero(base.jacobi(contraction))
    old.global_coefficients(contraction)
    print('All O parameters: exact dual-diagonal formula, Weyl conjugacy, nilpotent Casimir contraction, resonance closure: PASS', flush=True)


def k_bridge():
    epsilon = s.Symbol('epsilon')
    pi = six([a*(1+2*epsilon*b), a*c*(d+h)+b*(d+epsilon)+1,
              a*(d*d-epsilon*epsilon), c*(1+k*b*d+(2-k)*epsilon*b),
              k*(d-epsilon)*(1+b*(d+epsilon)), (k-1)*c*(d*d-epsilon*epsilon)])
    U, V, B = old.families()['K']
    base.zero(pi.subs(epsilon, 0)-regular.pi_matrix(U, V, B))
    base.zero(base.jacobi(pi))
    old.global_coefficients(pi)
    # Normalize both triangles. The displayed identity holds for arbitrary
    # nonzero epsilon; the checker verifies the normalized epsilon=1 slice,
    # and the independent scaling identity below covers every nonzero value.
    normalization = push(pi.subs(epsilon, 1)/2,
                         [a, 1+2*b, c/(d+1), (d-1)/(d+1)],
                         [a, (b-1)/2, 2*c/(1-d), (1+d)/(1-d)])
    expected = six([a*b, (h+1)*a*c/2+(b-d)/4, a*d,
                    b*c-k*c*d, k*b*d-k*d*d, (k-1)*c*d])
    base.zero(normalization-expected)
    # An epsilon-independent irreducible family and a dense nonzero-epsilon
    # normalization allow the boundary epsilon=0. First reduce epsilon to 1.
    ee = s.Symbol('ee', nonzero=True)
    reduced = push(pi.subs(epsilon, ee)/ee,
                   [ee*a, ee*b, c, d/ee], [a/ee, b/ee, c, ee*d])
    base.zero(reduced-pi.subs({epsilon: 1, h: h/ee}, simultaneous=True))
    # Compare with B^triangle's independently certified normal family.
    normalized = push(expected, [a, b/k, d, c], [a, k*b, d, c])
    F = six([a*b, a*c, (h+1)*a*d/2-c/4+k*b/4,
             k*b*c-c*c, b*d-c*d, (1-k)*c*d])
    base.zero(normalized-F)
    print('Universal K quadratic bridge, all-epsilon scaling, exact B^triangle normal form: PASS', flush=True)
    return pi


def special_memberships():
    families = old.families()
    K = regular.pi_matrix(*families['K']).subs(k, 1)
    shift = -(u+2*w)/h
    moved = push(K, [a, b+w*a, c+w+shift*d, d],
                 [a, b-w*a, c-w-shift*d, d])
    base.zero(moved-regular.pi_matrix(*families['Kone0']))
    # This rational equality is used only on h!=0; polynomial closedness
    # supplies h=0 without asserting that the rational map extends there.
    half = regular.pi_matrix(*families['Khalf'])
    epsilon = s.Symbol('epsilon')
    delta = six([-b*b, 2*b*c, b*d, 0, 0, 0])
    base.zero(base.jacobi(half+epsilon*delta))
    old.global_coefficients(half+epsilon*delta)
    conic = s.Matrix([[0, s.Rational(1, 2), 0],
                      [s.Rational(1, 2), 0, 0], [0, 0, -epsilon]])
    assert s.factor(conic.det()) == epsilon/4
    # The line x0=0 is tangent to x0*x1-epsilon*x2^2=0.
    two = regular.pi_matrix(*families['Ktwo'])
    switched = -push(two, [c/d, 1/d, a, b], [c, d, a/b, 1/b])
    base.zero(switched-six([a, b+d+v*c*c, -a+v*c*(b+d), -c, -2*(b+d), -c]))
    # Target basis f0=e2, f1=e1, f2=-v*e0 puts the regular boundary into N.
    T = s.Matrix([[0, 0, -v], [0, 1, 0], [1, 0, 0]])
    N0, H0, M0 = base.E(1, 2)-v*base.E(0, 1), s.diag(1, 0, -1), -base.E(2, 0)
    base.zero(T.inv()*N0*T-(base.E(1, 0)+base.E(2, 1)))
    base.zero(T.inv()*H0*T-s.diag(-1, 0, 1))
    base.zero(T.inv()*M0*T-v*base.E(0, 2))
    # m7=-v is nonzero; this is exactly the open regular chart. Its negative
    # branch has three distinct concurrent lines at nonzero branch parameter, whereas the
    # switched second pure is a double line plus a line. Thus it is on the
    # positive branch or the common branch parameter zero, both in J.
    one = regular.pi_matrix(*families['Kone1'])
    switched_one = -push(one, [c/d, 1/d, a, b], [c, d, a/b, 1/b])
    base.zero(switched_one-six([-r, b+u*c+d, v*c+r, -c, -b-d, -c]))
    print('Kone0 exact K group action; Khalf universal smooth-conic pencil; Ktwo regular-open/J reduction: PASS', flush=True)
    alpha = s.Symbol('alpha')
    Xi = six([-r, b+u*c+d, v*c+r, -c, -b-d, -c])
    sheared = push(Xi, [a+alpha*b, b, c, d+alpha*c],
                   [a-alpha*b, b, c, d-alpha*c])
    base.zero(sheared-Xi.subs({u: u-2*alpha, v: v+alpha*u-alpha**2}, simultaneous=True))
    lam, mu = s.symbols('lam mu', nonzero=True)
    nu = mu*mu/lam
    scaled = push(Xi.subs(u, 0)/mu, [lam*a, mu*b, nu*c, mu*d],
                  [a/lam, b/mu, c/nu, d/mu])
    base.zero(scaled-Xi.subs({u: 0, v: lam*lam*v/(mu*mu), r: lam*r}, simultaneous=True))
    base.zero(regular.pi_matrix(*families['Kone0']).subs(h, 0)
              -one.subs({r: 0, v: w*(w+u)}, simultaneous=True))
    representative = regular.dictionary(Xi.subs({u: 0, v: 1, r: 1}))
    J = s.Matrix(engine.derivative_matrix(representative))
    D = s.Matrix(engine.parameter_matrix(representative, [representative]))
    assert DomainMatrix.from_Matrix(J).convert_to(s.QQ).rank() == 63
    assert DomainMatrix.from_Matrix(D).convert_to(s.QQ).rank() == 15
    assert J*D == s.zeros(J.rows, D.cols)
    assert engine.rank_certificate(J.tolist())[3] == 53
    assert engine.rank_certificate(D.tolist())[3] == 8
    # A useful affine Lie-Poisson model, explicitly not a product-projective map.
    AA, WW, YY, ZZ = s.symbols('AA WW YY ZZ')
    forward = s.Matrix([a+v*c/2, b-d, b+d, c])
    differential = forward.jacobian(base.coords)
    affine_model = (differential*Xi*differential.T).subs(
        {a: AA-v*ZZ/2, b: (YY+WW)/2, c: ZZ, d: (YY-WW)/2}, simultaneous=True)
    base.zero(affine_model-six([-2*r, v*ZZ, YY+u*ZZ, -2*YY, -2*ZZ, 0]))
    pf = s.expand(Xi[0, 1]*Xi[2, 3]-Xi[0, 2]*Xi[1, 3]+Xi[0, 3]*Xi[1, 2])
    base.zero([pf-((b+d)**2+u*c*(b+d)-v*c*c)])
    print('Kone1: all generic parameters reduce to Xi(0,1,1), orbit15/J63, minors8/53; r=0 in B^triangle: PASS', flush=True)


if __name__ == '__main__':
    open_family_membership()
    k_bridge()
    special_memberships()
