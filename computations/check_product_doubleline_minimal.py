"""Minimal-nilpotent double-line boundary inputs and two 17-dimensional components.

2026-12-07 / v0.39. Python 3 + SymPy. No scratch inputs are needed.
The five boundary pencils are necessary normal forms, not a classification
of every completion. The six-parameter family is universally Poisson;
full 84-variable Jacobi and actual family/group/scale ranks certify its
component. Fixed-pure slices and full Poisson local rings are distinguished.
"""
import argparse
import sympy as s
from sympy.polys.matrices import DomainMatrix
import check_product_doubleline_regular as regular
from check_product_borel_secant_components import swap

base, engine = regular.base, regular.engine
a, b, c, d = base.coords
alpha, lam, p, q, r, sigma = s.symbols('alpha lam p q r sigma')
PARAMETERS = (alpha, lam, p, q, r, sigma)


def family():
    H = s.diag(-s.Rational(2, 3), s.Rational(1, 3), s.Rational(1, 3))
    U = base.E(1, 0)+(b+a*alpha)*base.E(2, 0)+a*(2*lam-1)*base.E(2, 1)
    T = 2*sigma-q*p+p*p+p*alpha
    W = -q+p*(2*lam-1)-alpha
    V = H+p*base.E(1, 0)+(a*T+b*q+r)*base.E(2, 0)+a*W*base.E(2, 1)
    B = sigma-lam*c*c-(p+alpha)*c
    return regular.pi_matrix(U, V, B)


def boundary_inputs():
    E = base.E
    pencils = [s.zeros(3), E(1, 0), b*E(1, 0),
               E(1, 0)+b*E(1, 2), E(1, 0)+b*E(2, 0)]
    for P in pencils:
        assert P*P == s.zeros(3)
        for ii in [(0, 1), (0, 2), (1, 2)]:
            for jj in [(0, 1), (0, 2), (1, 2)]:
                assert s.expand(P.extract(ii, jj).det()) == 0
    assert s.Matrix.hstack(E(1, 0), E(1, 2)).rank() == 1
    assert s.Matrix.vstack(E(1, 0), E(1, 2)).rank() == 2
    assert s.Matrix.hstack(E(1, 0), E(2, 0)).rank() == 2
    assert s.Matrix.vstack(E(1, 0), E(2, 0)).rank() == 1
    print('Five minimal/zero boundary pencils: rank-one, square-zero, image/kernel distinction: PASS', flush=True)


def global_coefficients(pi):
    polynomials = {ij: s.Poly(s.expand(pi[ij]), *PARAMETERS) for ij in engine.PAIRS}
    monomials = set().union(*(set(P.monoms()) for P in polynomials.values()))
    for mon in monomials:
        matrix = s.zeros(4)
        for ij, poly in polynomials.items():
            matrix[ij] = poly.coeff_monomial(mon)
            matrix[ij[::-1]] = -matrix[ij]
        engine.coordinates(regular.dictionary(matrix))


def new_components(show=False):
    pi = family()
    base.zero(base.jacobi(pi))
    global_coefficients(pi)
    pf = s.expand(pi[0, 1]*pi[2, 3]-pi[0, 2]*pi[1, 3]+pi[0, 3]*pi[1, 2])
    expected = -d+(lam-1)*a*c*c+(alpha-p+q)*a*c+b*(c+p-q)-a*(sigma+p*p-p*q)-r
    base.zero([pf-expected])
    assert pf.coeff(d) == -1
    # Every right mixed support is contained in <E10,E20,E21,H>.
    Ufield = [1, b+a*alpha+a*(2*lam-1)*c]
    Vfield = [c+p, d+a*(2*sigma-q*p+p*p+p*alpha)+b*q+r+a*(-q+p*(2*lam-1)-alpha)*c]
    base.zero([pi[0, 2]-Ufield[0], pi[0, 3]-Ufield[1],
               pi[1, 2]-Vfield[0], pi[1, 3]-Vfield[1]])
    rule = dict(zip(PARAMETERS, (0, 2, 0, 0, 0, 2)))
    point = regular.dictionary(pi.subs(rule))
    tangents = [regular.dictionary(pi.diff(v).subs(rule)) for v in PARAMETERS]
    for name, representative, directions, minors in [
            ('I_x', point, tangents, (10, 15)),
            ('I_y', swap(point), [swap(v) for v in tangents], (28, 83))]:
        J = s.Matrix(engine.derivative_matrix(representative))
        D = s.Matrix(engine.parameter_matrix(representative, directions+[representative]))
        assert J*D == s.zeros(J.rows, D.cols)
        for label, matrix, rank, minor in [('J', J, 67, minors[0]), ('D', D, 17, minors[1])]:
            assert all(value.is_Integer for value in matrix)
            assert DomainMatrix.from_Matrix(matrix).convert_to(s.QQ).rank() == rank
            certificate = engine.rank_certificate(matrix.tolist())
            assert certificate[0] == rank and certificate[3] == minor
            if show:
                print(name, label, certificate, flush=True)
        mixed = s.Matrix(8, 8, engine.coordinates(representative)[10:74])
        assert mixed.rank() == 4
        if name == 'I_x':
            assert engine.rank_certificate(mixed.tolist())[3] == 3
    base.zero([s.discriminant(sigma-lam*c*c-(p+alpha)*c, c)-(p+alpha)**2-4*lam*sigma])
    assert pi[2, 3].subs(rule) == 2-2*c*c
    print('Universal six-parameter Poisson family and factor swap: full J67/actual D17, '
          'JD=0, minors10/15 and28/83, mixed4, Pfaffian coefficient -d: PASS', flush=True)


def main(show=False):
    boundary_inputs()
    new_components(show)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
