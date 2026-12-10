"""Exclude a regular nilpotent mixed value at a concurrent cubic's center.

2026-12-10 / v0.64. All ten coefficients of the second pure cubic are kept.
Each elimination has a nonzero rational pivot; there is no generic-parameter
assumption, numerical sampling, saturation, or radical extraction.
"""
import sympy as s
from check_product_triangle_pure_reduction import comm, field
from check_product_order_two_pencil_tangent import coords, jacobi

a, b, c, d = coords
N = s.Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
T = s.Matrix([[0, 1, 0], [0, 0, -1], [0, 0, 0]])
M = s.Matrix([[0, 0, 0], [1, 0, 0], [0, -1, 0]])
H = s.diag(-1, 0, 1)
u, v, t, q, z = s.symbols('u v t q z')


def zero(items):
    assert all(s.expand(e) == 0 for e in items)


def matrix(prefix):
    x = s.symbols(prefix + '0:8')
    return s.Matrix([[x[0], x[2], x[3]], [x[4], x[1], x[5]],
                     [x[6], x[7], -x[0]-x[1]]]), x


def wedge(X, Y):
    return s.expand(X[0]*Y[1]-X[1]*Y[0])


def lie(X, B):
    return s.expand(X[0]*s.diff(B, c)+X[1]*s.diff(B, d)
                    -(s.diff(X[0], c)+s.diff(X[1], d))*B)


def initial_boundary(P):
    Q, qs = matrix('q')
    D, ds = matrix('d')
    L = u*N+v*N**2
    equations = (list(comm(Q, P)+P)+list(comm(Q, N)+comm(D, P)+N)
                 + list(comm(D, N)+comm(L, P)))
    solution, = s.linsolve(equations, qs+ds)
    substitution = dict(zip(qs+ds, solution))
    if P == T:
        rename = {ds[5]:t, qs[3]:q, ds[3]:z}
        expected_q = H+(t+u)*T+q*N**2
        expected_d = s.Matrix([[0, t+2*u, z], [0, 0, t], [0, 0, 0]])
    else:
        rename = {ds[5]:t}
        expected_q = s.Matrix([[1, 0, 0], [t, 0, 0], [-v, -t, -1]])
        expected_d = s.Matrix([[v, t, 2], [u, 0, t], [0, -u, -v]])
    zero(Q.subs(substitution).subs(rename)-expected_q)
    zero(D.subs(substitution).subs(rename)-expected_d)
    expected_free = set(rename)|({u, v} if P == M else {u})
    assert set().union(*(e.free_symbols for e in solution)) == expected_free
    return expected_q, expected_d


def all_equations(P):
    Q, D = initial_boundary(P)
    C, cs = matrix('c')
    K, ks = matrix('k')
    S, ss = matrix('s')
    bs = s.symbols('B0:10')
    B = sum(coefficient*monomial for coefficient, monomial in zip(
        bs, [1, c, d, c*c, c*d, d*d, c**3, c*c*d, c*d*d, d**3]))
    L = u*N+v*N**2
    Umat = P+a*C+b*N+a*a*K+a*b*L
    Vmat = Q+a*S+b*D+a*b*K+b*b*L
    U, V = field(Umat), field(Vmat)
    flat = {
        1:comm(Q, P)+P,
        2:comm(Q, C)+comm(S, P)-D-2*P,
        3:comm(Q, K)+comm(S, C)-C+D-2*K,
        4:comm(S, K)+K,
        5:comm(Q, N)+comm(D, P)+N,
        6:comm(Q, L)+comm(S, N)+comm(D, C)+comm(K, P)-2*L-2*N,
        7:comm(S, L)+comm(D, K)+comm(K, C)+L,
        8:comm(D, N)+comm(L, P),
        9:comm(D, L)+comm(K, N)+comm(L, C),
        10:comm(L, N),
    }
    Ja = lie(U, B)+wedge(U, U.diff(a))+wedge(V, U.diff(b))
    Jb = lie(V, B)+wedge(U, V.diff(a))+wedge(V, V.diff(b))
    pi = s.zeros(4)
    entries = {(0, 1):a*(a-1), (0, 2):U[0], (0, 3):U[1],
               (1, 2):V[0], (1, 3):V[1], (2, 3):B}
    for (i, j), e in entries.items():
        pi[i, j], pi[j, i] = e, -e
    actual = jacobi(pi)
    curvature = a*(a-1)*(Umat.diff(a)+Vmat.diff(b))-(2*a-1)*Umat+comm(Vmat, Umat)
    zero(s.Matrix(actual[:2])-field(curvature))
    zero([actual[2]-Ja, actual[3]-Jb])
    monomials = [1, a, a*a, a**3, b, a*b, a*a*b, b*b, a*b*b, b**3]
    zero(curvature-sum((monomial*flat[i+1] for i, monomial in enumerate(monomials)), s.zeros(3)))
    equations = {}
    for n, F in flat.items():
        for i in range(3):
            for j in range(3):
                if F[i, j] != 0:
                    equations[f'F{n}[{i}{j}]'] = s.expand(F[i, j])
    for label, expression in [('A', Ja), ('B', Jb)]:
        for exponent, coefficient in s.Poly(expression, a, b, c, d).terms():
            equations[label+str(exponent)] = coefficient
    symbols = {str(x):x for x in cs+ks+ss+bs+(u,v,t,q,z)}
    return equations, symbols


TRIANGULAR = [
    ('c6','0'), ('B1','0'), ('c4','-s6'), ('c7','-s6'), ('k6','s6'),
    ('s6','0'), ('k7','0'), ('B3','0'), ('s4','0'), ('s7','0'),
    ('k4','0'), ('k0','0'), ('k1','0'), ('c0','0'), ('c1','0'),
    ('B4','0'), ('B6','0'), ('B2','0'), ('B0','0'), ('B8','c3+q'),
    ('z','-q-v'), ('s0','-2*s1+u'), ('u','0'), ('k5','0'), ('k2','0'),
    ('c5','t'), ('B7','-t'), ('s1','0'), ('k3','0'), ('v','0'),
    ('c2','t'), ('s2','s5'), ('c3','-q'), ('s3','B5*q'), ('B5','2*t'),
    ('t','0'), ('B9','0'), ('q','2*s5'), ('s5','0'),
]
NONTRIANGULAR = [
    ('B0','0'), ('B1','-c6'), ('c3','1'), ('c2','s3'), ('c5','s3'),
    ('B8','-1'), ('s2','s3*t'), ('s5','s3*t'), ('k6','c6*u'), ('c6','0'),
    ('B5','-2*B7'), ('B7','0'), ('s3','-t'), ('B9','0'), ('B4','0'),
    ('k2','k5-v**2'), ('k5','-c4*t+s4'), ('k3','-t*v+u'),
    ('c0','-c1/2+v/2'), ('B3','c7+2*u'), ('k4','c4*u-u**2'),
    ('k7','c7*u+u**2'), ('s6','B2*v-u*v'), ('s0','-s1/2-t*v/2-1/2'),
    ('B2','c4/2+1/2'), ('k0','-k1/2+u*v/2'), ('c4','-u-3/2'),
    ('u','-1/2'), ('c1','-2*k1'), ('c7','1'), ('s4','-s7+v**2'),
    ('s1','-2*k1*t'), ('B6','k1+v/2'), ('s7','2*k1**2+k1*v+t/2'),
]


def eliminate(P, steps, verbose=False):
    equations, symbols = all_equations(P)
    for name, value in steps:
        variable = symbols[name]
        expression = s.sympify(value, locals=symbols)
        relation = variable-expression
        witness = None
        for label, equation in equations.items():
            coefficient = s.diff(equation, variable)
            if coefficient.is_number and coefficient != 0 and s.expand(equation-coefficient*relation) == 0:
                witness = label, coefficient
                break
        assert witness is not None, (name, value)
        if verbose:
            print(f'{name} = {value}: {witness}')
        equations = {label:s.expand(equation.subs(variable, expression))
                     for label, equation in equations.items()}
    if P == T:
        assert any(e.is_number and e != 0 for e in equations.values())
        print('Triangular regular-center branch: rational-pivot elimination gives 1=0: PASS')
    else:
        k = symbols['k1']
        g = s.expand(2*k*(v-2*k)*(v+2*k)+1)
        h = s.expand((v-2*k)*(v+2*k)**2)
        assert any(s.expand(e-3*g/4) == 0 for e in equations.values())
        assert any(s.expand(e-3*h/2) == 0 for e in equations.values())
        zero([2*g-g*g+4*k*k*(v-2*k)*h-1])
        print('Nontriangular regular-center branch: explicit polynomial certificate of 1: PASS')


def commuting_and_source():
    p, r, x, y = s.symbols('p r x y')
    P = p*N+r*N**2
    zero(comm(H+x*N+y*N**2, P)+P+r*N**2)
    q = s.symbols('q')
    obstruction = wedge(field(H+q*N**2), field(N))
    zero([obstruction-(c*c*d-2*d*d+q*d**3)])
    assert s.Poly(obstruction,c,d).coeff_monomial(d*d) == -2
    # A source scaling b' = lambda*b followed by pi/lambda gives
    # (P,R) -> (P/lambda,R/lambda**2). The target diagonal below restores R=N.
    lam = s.symbols('lambda', nonzero=True)
    diagonal = s.diag(lam**2,1,lam**-2)
    zero(diagonal*N*diagonal.inv()/lam**2-N)
    zero(diagonal*T*diagonal.inv()/lam-lam*T)
    zero(diagonal*M*diagonal.inv()/lam-M/lam**3)
    print('Commuting regular-center obstruction and actual source normalizations: PASS')


def main():
    import sys
    verbose = '--verbose' in sys.argv
    commuting_and_source()
    eliminate(T, TRIANGULAR, verbose)
    eliminate(M, NONTRIANGULAR, verbose)
    print('All regular nilpotent values at the concurrent center are excluded: PASS')


if __name__ == '__main__':
    main()
