#!/usr/bin/env python3
"""2026-12-08 / v0.41: the full reduced germ at omega_0 and a nilpotent.

Exact QQ identities.  Sixty-two Jacobi equations eliminate sixty-two
variables; only six complementary coordinates are nonzero.  The remaining
nine-variable germ has exactly three reduced formal branches.  D is a
nonzero square-zero element of the full (not reduced) local ring.
The set-theoretic exhaustion and formal algebra are proved in the manuscript.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product as engine
import check_product_triangle_one_boundary as boundary

ENTRIES = [
    {10: -1, 11: -1, 13: 1}, {11: -1, 17: 1},
    {19: -1, 21: 1}, {5: -1, 19: -1, 25: 1},
    {2: -2, 43: 1, 45: -1, 68: 1},
    {2: -1, 43: -1, 49: 1, 70: 1},
    {10: 2, 11: 2, 78: 1}, {10: 1, 11: 2, 79: 1},
    {11: 2, 80: 1},
]
CORRECTION_INDICES = (2, 43, 45, 49, 60, 62)


def zero(values):
    assert all(s.cancel(s.expand(q)) == 0 for q in values)


def rank(matrix):
    return DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()


def bivector(vector):
    return engine.sum_objects(zip(vector, engine.BASIS))


def normalize(obj):
    answer = {}
    for ij, poly in obj.items():
        values = {mon: s.expand(q) for mon, q in poly.items() if s.expand(q)}
        if values:
            answer[ij] = values
    return answer


def jacobi_vector(pi):
    return s.Matrix(engine.coordinates(normalize(engine.jacobi(pi)),
                                       engine.TARGET, engine.TKEYS))


def setup():
    point = boundary.shared.engine_bivector(
        boundary.minimal_family().subs(boundary.x, 0), {})
    jac = s.Matrix(engine.derivative_matrix(point))
    orbit = s.Matrix(engine.parameter_matrix(point, [point]))
    delta = s.zeros(84, 9)
    for j, entries in enumerate(ENTRIES):
        for i, value in entries.items():
            delta[i, j] = value
    assert rank(jac) == 62 and rank(orbit) == 13
    assert jac * delta == s.zeros(160, 9)
    assert rank(orbit.row_join(delta)) == 22
    rows, cols = list(jac.T.rref()[1]), list(jac.rref()[1])
    assert set(CORRECTION_INDICES).issubset(cols)
    inverse = jac.extract(rows, cols).inv()
    z, tau = s.symbols('z0:9'), s.symbols('t2 t43 t45 t49 t60 t62')
    correction = s.zeros(84, 1)
    for i, t in zip(CORRECTION_INDICES, tau):
        correction[i] = t
    d1 = delta*s.Matrix(z)
    pi = normalize(engine.sum_objects([(1, point), (1, bivector(d1+correction))]))
    jacobi = jacobi_vector(pi)
    return point, jac, orbit, delta, rows, cols, inverse, z, tau, correction, d1, pi, jacobi


def run():
    (point, jac, orbit, delta, rows, cols, inverse, z, tau,
     correction, d1, pi, jacobi) = setup()
    alpha, beta, r, ss, w, k, u, vv, v = z
    L, D, E = u+vv+v, alpha*ss-beta*r, r*v-ss*u
    t2, t43, t45, t49, t60, t62 = tau
    M = s.Matrix([
        [1-alpha+u-v+L, 0, ss, -r],
        [alpha+beta-r-ss-2*L, 1-ss, -2*ss, 2*r],
        [r-alpha, r, 1+r, 0], [ss-beta, -ss, 0, 1-r-2*ss],
    ])
    C = s.Matrix([
        w*(2*alpha-ss-2*u+2*v-2*L)+k*(alpha-r-u+v-L),
        w*(-2*alpha-2*beta+2*r+3*ss+4*L)+k*(-alpha-beta+3*r+2*ss+2*L),
        w*(2*alpha-2*r)+k*(alpha-2*r),
        w*(2*beta-3*ss)+k*(beta-r-2*ss),
    ])
    im = (inverse*jacobi[rows, :]).applyfunc(s.expand)
    expected = dict(zip(CORRECTION_INDICES, list(M*s.Matrix(tau[:4])+C)+[t60+D, t62-D]))
    zero([q-expected.get(i, 0) for i, q in zip(cols, im)])
    assert M.subs(dict.fromkeys(z, 0)) == s.eye(4)
    print('Full 84 variables: J62, orbit+scale13, quotient9; exact elimination to four linear corrections plus t60=-D,t62=D PASS')

    f = jacobi.subs({t60: -D, t62: D}).applyfunc(s.expand)
    zero([f[95]+2*(D-E), f[140]-D*(alpha-u), f[143]+D*(beta-v)])
    zero([2*D**2-(D*(D-E)+ss*D*(alpha-u)-r*D*(beta-v))])
    # These exact generators have zero quadratic term after elimination.
    cubic = {
        66: -D*(r-ss-2*u-vv), 68: D*(r-ss+vv+2*v),
        140: D*(alpha-u), 141: -D*(2*alpha+beta-3*u-vv-2*v),
        142: D*(alpha+2*beta-2*u-vv-3*v), 143: -D*(beta-v),
    }
    zero([f[i]-q for i, q in cubic.items()])
    quadratic = jacobi_vector(bivector(d1))
    image = jac[:, cols]
    obstruction = (quadratic-image*inverse*quadratic[rows, :]).applyfunc(s.expand)
    blocked = dict(zip(z, (-1, -1, 1, 2, 0, 0, 3, -8, 5)))
    zero(obstruction.subs(blocked))
    assert D.subs(blocked) == -1
    print('Six actual cubic initial equations; Gamma2 outside D=0 excluded; D^2=0 and D not in the quadratic initial ideal PASS')

    # Necessary reduced equations used in the complete case distinction.
    f_red = jacobi.subs({t60: 0, t62: 0}).applyfunc(s.expand)
    zero([f_red[40]-D, f_red[85]-2*(alpha*v-beta*u), f_red[95]-2*E,
          f_red[43]+D+2*r*L, f_red[47]+D-2*ss*L,
          f_red[84]-((alpha-2*u)*L-(alpha*v-beta*u)),
          f_red[86]-((2*v-beta)*L-(alpha*v-beta*u)),
          f_red[150]+w*(r-u), f_red[153]+k*(ss-v),
          f_red[151]-((r+ss+vv)*w+(u-r)*k),
          f_red[152]-((v-ss)*w+(r+ss+vv)*k),
          f_red[50]-((alpha-ss-2*u-vv)*w+(alpha-r)*k),
          f_red[52]-((ss-beta)*w+(r-beta+vv+2*v)*k)])

    # The only exceptional case in the reduced exhaustion: r=u,s=v,
    # alpha=u,beta=v,L=0.  All remaining equations are the two displayed
    # products; the residual 2x2 matrix has unit determinant at the origin.
    special = {alpha: u, beta: v, r: u, ss: v, vv: -u-v}
    den = (u-1)*(v-1)
    special_t = {
        t2: (k*u*v+k*u-k*v+2*u*v*w-v*w)/den,
        t43: -(-k*u*v+2*k*u+k*v+u*v*w+v*w)/den,
        t45: u*(k+v*w)/den,
        t49: -(k*u*v-k*u-k*v-v*w)/den,
        t60: 0, t62: 0,
    }
    remainder = [s.factor(s.cancel(q.subs(special).subs(special_t))) for q in jacobi]
    products = [(w+k)*(k*u+2*u*w+v*w-2*w)/den,
                (w+k)*(k*u-2*k-v*w)/den]
    assert set(remainder) == {s.Integer(0), *(s.factor(q) for q in products)}
    zero([s.det(s.Matrix([[u, 2*u+v-2], [u-2, -v]]))+2*(u-1)*(u+v-2)])
    print('Exact reduced equations and the final unit-determinant exclusion PASS')

    # Reverse inclusions: all three cones lift by explicit actual families.
    gamma0 = {alpha: 2*u, beta: 2*v, r: 0, ss: 0, w: 0, k: 0}
    zero(jacobi.subs(dict.fromkeys(tau, 0)).subs(gamma0))
    gamma1 = [w, k, L, D, alpha*v-beta*u, E]
    gb1 = s.groebner(gamma1, *z)
    assert all(gb1.reduce(s.expand(q))[1] == 0 for q in jacobi.subs(dict.fromkeys(tau, 0)))
    denominator = (u-1)*(alpha-u+v-1)
    gamma3_t = {
        t2: w*((u-1)*alpha-u*u+u*v)/denominator,
        t43: -w*(2*u*alpha-alpha-beta-2*u*u+2*u*v-u+v)/denominator,
        t49: w*(u*alpha-beta-u*u+u*v-u+v)/denominator,
        t60: 0, t62: 0,
    }
    gamma3_t[t45] = gamma3_t[t2]
    gamma3 = {r: u, ss: v, k: -w, vv: -u-v}
    gb3 = s.groebner([alpha*v-beta*u], alpha, beta, u, v, w)
    for q in jacobi:
        numerator = s.fraction(s.cancel(q.subs(gamma3).subs(gamma3_t)))[0]
        assert gb3.reduce(s.expand(numerator))[1] == 0
    assert denominator.subs({alpha: 0, u: 0, v: 0}) == 1
    print('Gamma0 and Gamma1 linear lifts; Gamma3 rational lift regular at its vertex; every reduced branch lifts PASS')

    # Concrete one-boundary membership inputs, after constant conjugacy.
    Eij = boundary.E
    G = s.eye(3)-Eij(2, 0)
    A0 = s.Matrix([[-vv, 0, -2*v], [0, 0, 0], [2*u, 0, vv]])
    transformed = G*A0*G.inv()
    zero(transformed-s.Matrix([[-vv-2*v, 0, -2*v],
                               [0, 0, 0], [2*L, 0, vv+2*v]]))
    assert G*(Eij(0, 1)+Eij(2, 1))*G.inv() == Eij(0, 1)
    Hsample = s.Matrix([[3, 0, -6], [0, 2, 0], [2, 0, -5]])
    assert set(Hsample.eigenvals()) == {s.Integer(1), s.Integer(2), s.Integer(-3)}
    print('Gamma0 old resonance parameters and Gamma1 nonresonant grading sample PASS')

    # Three genuine globally Poisson sample points; local dimensions follow
    # from the formal branch proof, memberships from the manuscript.
    samples = [
        ('Gamma0', dict(zip(z, (4, 10, 0, 0, 0, 0, 2, 7, 5))), dict.fromkeys(tau, 0), 68, 3),
        ('Gamma1', dict(zip(z, (5, 15, 2, 6, 0, 0, 3, -12, 9))), dict.fromkeys(tau, 0), 67, 3),
        ('Gamma3', {alpha: 10, beta: 25, u: 2, v: 5, w: 7}, gamma3_t, 67, 5),
    ]
    for name, values, corrections, expected_rank, mixed in samples:
        vector = d1+correction
        if name == 'Gamma3':
            vector = vector.subs(gamma3)
        vector = vector.subs(corrections).subs(values)
        sample = normalize(engine.sum_objects([(1, point), (1, bivector(vector))]))
        assert not normalize(engine.jacobi(sample))
        assert rank(engine.derivative_matrix(sample)) == expected_rank
        assert rank(s.Matrix(8, 8, engine.coordinates(sample)[10:74])) == mixed
        print(f'{name}: full Jacobi {expected_rank}, mixed {mixed} exact QQ PASS')
    print('PASS: exact reduced completion with three branches and a nonzero square-zero element; no full primary decomposition asserted.')


if __name__ == '__main__':
    run()
