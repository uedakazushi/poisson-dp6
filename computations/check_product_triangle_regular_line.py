"""One-dimensional regular triangle boundary forces a Poisson boundary.

2026-12-10 / v0.56. Exact QQ identities; no regularity or generic parameter
assumption on the other two boundary pairs or on the ten coefficients of B.
Closed-point implication v**2=0 -> v=0 belongs to the accompanying proof.
"""
import sympy as s
from check_product_triangle_pure_reduction import comm, field
from check_product_order_two_pencil_tangent import E, coords

c, d = coords[2:]
N = E(0, 1) + E(1, 2)
D = s.diag(1, 0, -1)


def zero(expressions):
    assert all(s.expand(q) == 0 for q in expressions)


def wedge(left, right):
    return s.expand(s.det(s.Matrix.hstack(field(left), field(right))))


def lie(matrix, polynomial):
    p, q = field(matrix)
    return s.expand(p*s.diff(polynomial, c) + q*s.diff(polynomial, d)
                    - (s.diff(p, c) + s.diff(q, d))*polynomial)


def matrix(prefix):
    x = s.symbols(prefix + ':8')
    return s.Matrix([[x[0], x[1], x[2]], [x[3], x[4], x[5]],
                     [x[6], x[7], -x[0]-x[4]]]), x


def coeffs(polynomial):
    return s.Poly(s.expand(polynomial), c, d).coeffs()


def pencil_and_source():
    A, av = matrix('a')
    central = next(iter(s.linsolve(list(comm(A, N)), av)))
    assert central == (0, av[5], av[2], 0, 0, av[5], 0, 0)
    grading = next(iter(s.linsolve(list(comm(A, N)-N), av)))
    assert grading == (1, av[5], av[2], 0, 0, av[5], 0, 0)
    h, h2 = s.symbols('h h2')
    Z = h*N + h2*N**2/2
    g, gi = s.eye(3)+Z+Z**2/2, s.eye(3)-Z+Z**2/2
    zero(g*(D+h*N+h2*N**2)*gi-D)
    p, r, q, q2, ell, ell2 = s.symbols('p r q q2 ell ell2')
    Q, L = q*N+q2*N**2, ell*N+ell2*N**2
    combination = wedge(r**2*Q+p**2*L-p*r*D, N)
    zero([combination-(r*r*q2+p*p*ell2)*d**3+p*r*d*(2*d-c*c)])
    assert s.Poly(combination, c, d).coeff_monomial(c**2*d) == p*r
    assert s.Poly(combination, c, d).coeff_monomial(d**3) == r*r*q2+p*p*ell2
    # Actual vertex transposition [x0:x1:x2] -> [x2:x1:x0], followed by -pi.
    a, b, u, v = s.symbols('a b u v')
    source_jacobian = s.Matrix([a/b, 1/b]).jacobian([a, b])
    assert s.simplify(source_jacobian.det()*a*b + a/b**2) == 0
    P, R = s.symbols('P R')  # Scalar placeholders: the identity is entrywise.
    assert s.expand((-v*(P+b*R)).subs(b, 1/v)+R+v*P) == 0
    assert s.simplify((-source_jacobian.det()*a*b).subs({a:u/v, b:1/v}, simultaneous=True)-u*v) == 0
    print('Regular-pencil centralizer, grading, scalar endpoint obstruction and actual vertex swap: PASS')


def last_boundary_coefficient():
    A, av = matrix('a')
    kernel = next(iter(s.linsolve(coeffs(wedge(A, N)), av)))
    assert kernel == (0, av[5], 0, 0, 0, av[5], 0, 0)
    ell, z = s.symbols('ell z')
    # For ell != 0, T7 combined with T2 forces A=-D+z*N.
    zero(comm(D, ell*N)+comm(ell*N, -D+z*N)+ell*N-3*ell*N)
    print('L=ell*N is forced to vanish by T7, T2 and F12: PASS')


def complete_linear_subsystem():
    A, av = matrix('a')
    K, kv = matrix('k')
    bs = s.symbols('b:10')
    monomials = [c**i*d**j for i in range(4) for j in range(4-i)]
    B = sum(coef*monomial for coef, monomial in zip(bs, monomials))
    equations = (list(comm(D, A)+comm(K, N))
                 + coeffs(lie(D, B)+wedge(N, K))
                 + coeffs(lie(N, B)-wedge(A, N)))
    variables = av+kv+bs
    solutions = s.linsolve(equations, variables)
    assert len(solutions) == 1
    solution = next(iter(solutions))
    sub = dict(zip(variables, solution))
    x, y, z, u, v, w, t, k = s.symbols('x y z u v w t k')
    rename = {bs[2]:x, bs[3]:y, bs[5]:z, bs[6]:u,
              bs[7]:v, bs[8]:w, bs[9]:t, kv[5]:k}
    free = set().union(*(q.free_symbols for q in solution))
    assert free == set(rename)
    aa = s.Matrix([[z+t, x+w, u], [-v, -z-2*t, -w], [0, v, t]])
    kk = s.Matrix([[-(2*x+w)/3, -2*u+k, -3*y],
                   [0, (x+2*w)/3, k], [v, 0, (x-w)/3]])
    bb = x*d*d+y*d**3+z*c*d+u*c*d*d+v*(c*c-d)+w*c*c*d+t*c**3
    zero(A.subs(sub).subs(rename)-aa)
    zero(K.subs(sub).subs(rename)-kk)
    zero([B.subs(sub).subs(rename)-bb])
    print('All 26 coefficients of A,K,B: complete eight-parameter linear solution: PASS')
    return aa, kk, bb, (x, y, z, u, v, w, t, k)


def closed_point_elimination():
    A, K, B, variables = complete_linear_subsystem()
    x, y, z, u, v, w, t, k = variables
    F = (comm(D, K)+comm(K, A)+K).applyfunc(s.expand)
    T0, T6 = lie(A, B)+2*wedge(N, K), lie(K, B)+wedge(A, K)
    C0, C6 = s.Poly(T0, c, d), s.Poly(T6, c, d)
    assert C0.coeff_monomial(c) == -3*v*v
    zero([F[0, 0].subs(v, 0)+(2*x+w)/3,
          F[1, 1].subs(v, 0)-(x+2*w)/3])
    assert s.Matrix([[2, 1], [1, 2]]).det() == 3
    sub = {v:0, x:0, w:0}
    assert C0.coeff_monomial(c*d*d).subs(sub) == 4*u
    sub[u] = 0
    zero([F[1, 2].subs(sub)-C6.coeff_monomial(c*c*d).subs(sub)/2-2*k])
    sub[k] = 0
    zero([F[0, 2].subs(sub)-3*y*(z-3),
          C0.coeff_monomial(d**3).subs(sub)-3*y*(t+2),
          C0.coeff_monomial(c**3).subs(sub)+3*t*(z+2*t)])
    # y != 0 forces z=3,t=-2, contradicting the remaining cubic coefficient.
    assert (-3*t*(z+2*t)).subs({z:3, t:-2}) == -6
    sub[y] = 0
    zero(K.subs(sub))
    zero(A.subs(sub)-s.diag(z+t, -z-2*t, t))
    zero([B.subs(sub)-z*c*d-t*c**3])
    print('Explicit coefficient elimination forces K=0 at every complex closed point: PASS')


def main():
    pencil_and_source()
    last_boundary_coefficient()
    closed_point_elimination()
    print('One-dimensional regular boundary has another Poisson boundary: PASS; no new component count.')


if __name__ == '__main__':
    main()
