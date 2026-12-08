"""The sigma=2 constant boundary: a two-variable square-zero transverse ring.

2026-12-08 / v0.53. Python 3 + SymPy; exact arithmetic over QQ.
The full 84-variable Jacobi differential, the actual group-and-scale orbit,
and all three transverse quadratic obstructions are used. No fixed-slice
tangent dimension is substituted for the full Poisson scheme.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_nonzero_boundary as common
from check_product_triangle_zero_pure_components import integer_columns

g, base, regular, engine = common.g, common.base, common.regular, common.engine
a, b, c, d = base.coords


def family(p, x, y):
    """All parameters, including p=0 and the orbit-boundary special values."""
    return g.six([
        a, 1+a*p+2*a*d-p*a*a*d, 0,
        c-p*b+b*d+a*(x+y*d+c*d)-p*a*b*d,
        2*d+a*d*d, d*d+2*p*d])


def transverse():
    """Two explicit integral global bivectors at family(1,2,3)."""
    X = g.six([
        -2*a*a+2*a*b+a+2*b,
        a*a*c*d-a*c*d-3*a*d+b*d+3*b-2,
        a*a*d*d-a*d*d+3*a*d-3*d,
        a*b*c*d+b*c*d+3*b*d+c*c+c,
        a*b*d*d+b*d*d+3*b*d+c*d-4*d, 0])
    Y = g.six([
        2*a**3-2*a*a*b-a*a+2*a*b+3*a+b,
        -2*a*a*c-a*c+c,
        -a*a*d+a*d-a-d-1,
        -2*a*b*c+a*c*c+5*a*c+b*c+c*c+3*c,
        -a*b*d+a*c*d+a*d-2*a+2*b*d+b+c*d+c,
        2*c])
    return X, Y


def universal_family():
    p, x, y = s.symbols('p x y')
    pi = family(p, x, y)
    base.zero(base.jacobi(pi))
    g.globality(pi, (p, x, y))
    N, M = g.projective(p0=1), s.zeros(3)
    D = g.projective(p0=p, p2=2)
    C = g.projective(p1=1, q2=2)
    H = g.projective(p0=-p, p2=1)
    P = g.projective(p0=x, p2=y, p4=1)
    K, L = g.projective(p2=-p), s.zeros(3)
    U, V = common.matrices(N, M, D, C, H, P, K, L)
    B = d*d+2*p*d
    base.zero(pi-regular.pi_matrix(U, V, B))
    F, Q = common.conditions(N, M, D, C, H, P, K, L, B)
    base.zero([q for matrix in F.values() for q in matrix]+list(Q.values()))
    pf = pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2]
    base.zero([pf-d*(a*d+1)*(a*a*d*p-2*a*d-2)])
    # A four-dimensional target support bounds every mixed rank by four.
    T = g.projective(p2=1)
    R = g.projective(p4=1)
    base.zero(D-p*N-2*T)
    base.zero(H+p*N-T)
    base.zero(P-x*N-y*T-R)
    base.zero(K+p*T)
    assert s.Matrix.hstack(*[matrix.reshape(9, 1) for matrix in (N, T, C, R)]).rank() == 4
    permutation = (2, 3, 0, 1)
    exchanged = pi.subs({a: c, b: d, c: a, d: b}, simultaneous=True).extract(
        permutation, permutation)
    base.zero(base.jacobi(exchanged))
    g.globality(exchanged, (p, x, y))
    print('Universal sigma=2 family: full 10+8 equations, Jacobi/globality, '
          'Pfaffian, mixed support4, and factor exchange: PASS', flush=True)


def full_local_certificate(show=False):
    point = regular.dictionary(family(1, 2, 3))
    J = s.Matrix(engine.derivative_matrix(point))
    G = s.Matrix(engine.parameter_matrix(point, []))
    D = s.Matrix(engine.parameter_matrix(point, [point]))
    objects = [regular.dictionary(pi) for pi in transverse()]
    E = s.Matrix.hstack(*[s.Matrix(engine.coordinates(pi)) for pi in objects])
    base.zero(J*D)
    base.zero(J*E)
    obstruction = s.Matrix.hstack(
        s.Matrix(engine.coordinates(engine.jacobi(objects[0]), engine.TARGET, engine.TKEYS)),
        s.Matrix(engine.coordinates(engine.jacobi_derivative(*objects), engine.TARGET, engine.TKEYS)),
        s.Matrix(engine.coordinates(engine.jacobi(objects[1]), engine.TARGET, engine.TKEYS)))
    for name, matrix, rank, minor in [
            ('J', J, 66, 80), ('G', G, 15, 29), ('G+scale', D, 16, 73),
            ('G+scale+X+Y', D.row_join(E), 18, 34),
            ('J+all three quadratic obstructions', J.row_join(obstruction), 69, 7)]:
        assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank
        certificate = engine.rank_certificate(integer_columns(matrix))
        assert certificate[0] == rank and certificate[3] == minor
        if show:
            print(name, certificate, flush=True)
    assert s.Matrix(8, 8, engine.coordinates(point)[10:74]).rank() == 4
    # The reduced orbit has dimension16, the full tangent has dimension18,
    # and Sym^2 of its two-dimensional transverse quotient maps injectively
    # to coker(J). The manuscript's equivariant formal-slice and Nakayama
    # argument then gives the full ring C[[t_1,...,t_16,u,v]]/(u,v)^2.
    print('Full local certificate: QQ ranks J66/G15/GS16/GSXY18/JQ69, '
          'minors80/29/73/34/7, JD=JE=0, mixed4: PASS', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates', action='store_true')
    args = parser.parse_args()
    universal_family()
    full_local_certificate(args.certificates)


if __name__ == '__main__':
    main()
