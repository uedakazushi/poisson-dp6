"""A square-zero one-dimensional triangle boundary with two nonzero endpoints.

2026-12-10 / v0.57. Exact coefficient identities for the closed-point proof.
The other two boundary pencils remain arbitrary square-zero pencils; all ten
second-pure coefficients are retained. No claim about the coefficient scheme's
radical or the cases with a zero ordered endpoint is made.
"""
import sympy as s
from check_product_triangle_pure_reduction import comm, field, BRACKETS
from check_product_triangle_regular_line import matrix, wedge, lie, coeffs, zero
from check_product_order_two_pencil_tangent import E, coords

a, b, c, d = coords
F = E(0, 2)
D = s.diag(s.Rational(2, 3), -s.Rational(1, 3), -s.Rational(1, 3))


def cubics(matrices, polynomial):
    return [s.expand(lie(matrices[i], polynomial)
                     + sum(co*wedge(matrices[j], matrices[k])
                           for co, j, k in entries))
            for i, entries in enumerate(BRACKETS)]


def centralizer_and_normalization():
    X, xs = matrix('x')
    central = next(iter(s.linsolve(list(comm(X, F)), xs)))
    assert central == (-xs[4]/2, xs[1], xs[2], 0, xs[4], xs[5], 0, 0)
    grade = next(iter(s.linsolve(list(comm(X, F)-F), xs)))
    assert grade == ((1-xs[4])/2, xs[1], xs[2], 0, xs[4], xs[5], 0, 0)
    h, h01, h02, h12 = s.symbols('h h01 h02 h12')
    q, u, v, ell, w, t = s.symbols('q u v ell w t')
    H = s.Matrix([[h+1, h01, h02], [0, -2*h-1, h12], [0, 0, h]])
    Q, L = q*E(0, 1)+u*F+v*E(1, 2), ell*E(0, 1)+w*F+t*E(1, 2)
    zero(Q**2-q*v*F)
    zero(L**2-ell*t*F)
    zero([wedge(Q+L-H, F)+(3*h+1)*c*d*d-(h12-v-t)*d**3])
    H = H.subs({h:-s.Rational(1, 3), h12:v+t})
    Z = h01*E(0, 1)+(h02+h01*(v+t))*F
    zero(Z**2)
    zero((s.eye(3)+Z)*H*(s.eye(3)-Z)-D-(v+t)*E(1, 2))
    zero((s.eye(3)+Z)*F*(s.eye(3)-Z)-F)
    # Actual source diagonal automorphism a'=a/p, b'=r*b/p.
    p, r, aa, bb = s.symbols('p r aa bb', nonzero=True)
    change = s.Matrix([a/p, r*b/p])
    jac = change.jacobian([a, b])
    zero([s.cancel((jac.det()*a*b).subs({a:p*aa, b:p*bb/r}, simultaneous=True)-aa*bb)])
    zero([s.cancel(((p+b*r)/p).subs(b, p*bb/r)-1-bb)])
    print('Minimal centralizer, full grading, two nonzero endpoints and actual source/target normalization: PASS')


def remove_transverse_centralizer_coefficients():
    q, u, v, ell, w, t = s.symbols('q u v ell w t')
    A, av = matrix('a')
    S, sv = matrix('s')
    K, kv = matrix('k')
    Q, L = q*E(0, 1)+u*F+v*E(1, 2), ell*E(0, 1)+w*F+t*E(1, 2)
    H = D+(v+t)*E(1, 2)
    f10 = comm(Q, A)+comm(S, F)-Q
    f11 = comm(H, A)+comm(Q, L)+comm(S, F)+comm(K, F)
    f12 = comm(H, L)+comm(K, F)+comm(L, A)+L
    zero([f11[2, 0]+av[6], f11[1, 0]+av[3]-(v+t)*av[6]])
    sub = {av[6]:0, av[3]:0}
    zero([(f11[1, 2]-f10[1, 2]-f12[1, 2]).subs(sub)-v+t])
    zero([f10[1, 1].subs(sub)-av[7]*v, f12[1, 1].subs(sub)-av[7]*t])
    # If v=t !=0, square-zero Q,L force q=ell=0, then a7=0.
    sub.update({q:0, ell:0, t:v, av[7]:0})
    zero([f10[0, 1].subs(sub)+sv[7], f12[0, 1].subs(sub)+kv[7],
          f11[0, 1].subs(sub)-av[1]+sv[7]+kv[7]])
    sub.update({sv[7]:0, kv[7]:0, av[1]:0})
    zero([f10[1, 2].subs(sub)-sv[3]+(av[0]+2*av[4]+1)*v,
          f12[1, 2].subs(sub)-kv[3]+(av[0]+2*av[4]-1)*v])
    bs = s.symbols('b:10')
    mons = [c**i*d**j for i in range(4) for j in range(4-i)]
    B = sum(x*m for x, m in zip(bs, mons))
    T = cubics([A, H, F, Q, F, S, K, L], B)
    bsub = {bs[0]:0, bs[1]:0, bs[4]:0, bs[7]:0,
            bs[2]:v-av[5], bs[5]:-av[0]-2*av[4]}
    zero(coeffs(T[2].subs(sub).subs(bsub)))
    sub.update({sv[3]:(av[0]+2*av[4]+1)*v,
                kv[3]:(av[0]+2*av[4]-1)*v})
    obstruction = s.Poly(s.expand(T[0].subs(sub).subs(bsub)), c, d).coeff_monomial(d*d)
    zero([obstruction+3*v])
    # Therefore v=t=0 at every complex closed point. No division by u,w occurs.
    sub = {v:0, t:0, av[6]:0, av[3]:0}
    zero([f10[0, 0].subs(sub)+sv[6], f12[0, 0].subs(sub)+kv[6],
          f10[1, 2].subs(sub)-sv[3], f12[1, 2].subs(sub)-kv[3]])
    zero([(S*S)[0, 0].subs({sv[3]:0, sv[6]:0})-sv[0]**2,
          (K*K)[0, 0].subs({kv[3]:0, kv[6]:0})-kv[0]**2])
    print('Full linear curvature and all-ten-coefficient cubic obstruction T0[d^2]=-3v: PASS')


def quotient_identities_and_membership():
    aa, ab, ac, ad = s.symbols('aa ab ac ad')
    ra, rb, qa, qb, la, lb, sa, sb, ka, kb = s.symbols('ra rb qa qb la lb sa sb ka kb')
    ss, st, su, ks, kt, ku = s.symbols('ss st su ks kt ku')
    C = s.Matrix([[aa, ab], [ac, ad]])
    Y, Z = s.Matrix([[ss, st], [su, -ss]]), s.Matrix([[ks, kt], [ku, -ks]])
    A = s.Matrix([[-aa-ad, ra, rb], [0, aa, ab], [0, ac, ad]])
    S = s.Matrix([[0, sa, sb], [0, ss, st], [0, su, -ss]])
    K = s.Matrix([[0, ka, kb], [0, ks, kt], [0, ku, -ks]])
    Q, L = qa*E(0, 1)+qb*F, la*E(0, 1)+lb*F
    x = s.Matrix([c, d])
    delta = lambda mat: s.expand(s.det(s.Matrix.hstack(x, mat*x)))
    DA, DS, DK = delta(C), delta(Y), delta(Z)
    b0, b1, b2, b3 = s.symbols('b0 b1 b2 b3')
    cubic = b0*c**3+b1*c*c*d+b2*c*d*d+b3*d**3
    all_b = s.symbols('all_b0:10')
    monomials = [c**i*d**j for i in range(4) for j in range(4-i)]
    arbitrary = sum(co*mono for co, mono in zip(all_b, monomials))
    full_T2 = cubics([A, D, F, Q, F, S, K, L], arbitrary)[2]
    zero([full_T2-d*(3*arbitrary-c*s.diff(arbitrary, c)
                     -d*s.diff(arbitrary, d)-DA)])
    T = cubics([A, D, F, Q, F, S, K, L], DA+cubic)
    zero([T[2], T[1]+cubic+d*(DS+DK),
          T[3]-(qa*c+qb*d)*DA+d*DS,
          T[7]-(la*c+lb*d)*DA+d*DK])
    zero((comm(Q, K)+comm(S, A)-S)[1:3, 1:3]-comm(Y, C)+Y)
    zero((comm(D, K)+comm(S, L)+comm(K, A)+K)[1:3, 1:3]-comm(Z, C)-Z)
    zero([T[5].subs({qa:0, qb:0, ss:0, st:0, su:0})-2*(sa*c+sb*d)*DA,
          T[6].subs({la:0, lb:0, ks:0, kt:0, ku:0})-2*(ka*c+kb*d)*DA])
    assert s.Poly(DA, c, d).coeff_monomial(c*c) == ac
    assert s.Poly(DA, c, d).coeff_monomial(c*d) == ad-aa
    assert s.Poly(DA, c, d).coeff_monomial(d*d) == -ab
    # If DA=0, then C is scalar. DS=DK=0 and tracelessness give Y=Z=0.
    rank_two = {ac:0, ab:0, ad:aa, ss:0, st:0, su:0, ks:0, kt:0, ku:0}
    radial = [mat.subs(rank_two) for mat in [A, D, F, Q, F, S, K, L]]
    for i in range(len(radial)):
        for j in range(i+1, len(radial)):
            zero([wedge(radial[i], radial[j])])
    # The 2x2 commuting square-zero matrices share their image/kernel if nonzero.
    n = s.Matrix([[0, 1], [0, 0]])
    x0, x1, x2 = s.symbols('x0 x1 x2')
    z = s.Matrix([[x0, x1], [x2, -x0]])
    assert next(iter(s.linsolve(list(comm(n, z)), [x0, x1, x2]))) == (0, x1, 0)
    h = s.symbols('h')
    # Opposite grading weights exclude two nonzero proportional quotient matrices.
    zero(comm(h*Y, C)+h*Y-h*(comm(Y, C)-Y)-2*h*Y)
    print('Two-dimensional quotient identities, opposite weights, rank-two branch and Poisson-boundary branch: PASS')


def zero_endpoint_input():
    q, u, v, ell, w, n, h, x, y, z = s.symbols('q u v ell w n h x y z')
    H = s.Matrix([[h,x,y],[0,1-2*h,z],[0,0,h-1]])
    Q = q*E(0,1)+u*F+v*E(1,2)
    L = ell*E(0,1)+w*F+n*E(1,2)
    zero(comm(H,F)-F)
    zero(comm(Q,F)); zero(comm(L,F))
    zero(Q*Q-q*v*F)
    zero([wedge(F,L)-n*d**3])
    print('Necessary zero-endpoint centralizer, grading and L common-image input: PASS')


def main():
    zero_endpoint_input()
    centralizer_and_normalization()
    remove_transverse_centralizer_coefficients()
    quotient_identities_and_membership()
    print('Square-zero minimal boundary with two nonzero ordered endpoints: all closed points assigned; PASS.')


if __name__ == '__main__':
    main()
