"""Seven-dimensional alternating forms reduce rank-seven supports to GL(3).

2026-12-10 / v0.62.  Exact exterior algebra verifies the two nondegenerate
symmetric forms, their 1+6 eigenspaces, the further 3+3 splitting, and every
parameter of the resulting necessary normal form.  The manuscript proves
why the two Cartan pullbacks force these splittings.  This is not a solution
of the remaining full Jacobi equations or a component-membership proof.
"""
from itertools import combinations

import sympy as s

import check_product_puremixed_rankseven_cartan as cartan

E = cartan.E


def wedge(left, right):
    result = {}
    for il, vl in left.items():
        for ir, vr in right.items():
            if set(il).intersection(ir):
                continue
            indices = il+ir
            sign = (-1)**sum(indices[i] > indices[j]
                             for i in range(len(indices))
                             for j in range(i+1, len(indices)))
            key = tuple(sorted(indices))
            result[key] = result.get(key, 0)+sign*vl*vr
    return {k: s.expand(v) for k, v in result.items() if s.expand(v) != 0}


def interior(form, index):
    return {tuple(j for j in indices if j != index):
            (-1)**indices.index(index)*value
            for indices, value in form.items() if index in indices}


def restrict(threeform, columns):
    """Pull back a three-form by an 8-by-n matrix of column coordinates."""
    result = {}
    for indices in combinations(range(columns.cols), 3):
        selected = columns[:, list(indices)]
        value = sum(threeform[i]*selected[list(triple), :].det()
                    for i, triple in enumerate(cartan.TRIPLES))
        if s.expand(value) != 0:
            result[indices] = s.expand(value)
    return result


def symmetric_form(threeform):
    """B_eta(u,v) vol7=(i_u eta) wedge (i_v eta) wedge eta."""
    top = tuple(range(7))
    contractions = [interior(threeform, i) for i in range(7)]
    return s.Matrix([[wedge(wedge(contractions[i], contractions[j]),
                            threeform).get(top, 0)
                      for j in range(7)] for i in range(7)])


def six_endomorphism(threeform):
    """i_{K_eta(v)} vol6=(i_v eta) wedge eta."""
    result = s.zeros(6)
    for i in range(6):
        fiveform = wedge(interior(threeform, i), threeform)
        for j in range(6):
            indices = tuple(k for k in range(6) if k != j)
            result[j, i] = (-1)**j*fiveform.get(indices, 0)
    return result


def check_rational_metrics(forms):
    Z = E(0, 2)+E(1, 0)+E(2, 1)
    z = cartan.coordinates(Z)
    pivot = next(i for i in range(8) if z[i] != 0)
    quotient = s.eye(8)[:, [i for i in range(8) if i != pivot]]
    gram = s.Matrix([[s.trace(x*y) for y in cartan.BASIS]
                     for x in cartan.BASIS])
    # The columns of dual lie in Z-perp and are trace-dual to the quotient.
    equations = (quotient.T*gram).col_join(z.T*gram)
    dual = equations.inv()[:, :7]
    assert quotient.T*gram*dual == s.eye(7)
    assert z.T*gram*dual == s.zeros(1, 7)
    null = (cartan.contraction(Z)*forms).nullspace()
    assert len(null) == 1 and null[0][0] != 0
    tau = forms*(null[0]/null[0][0])
    source = symmetric_form(restrict(tau, quotient))
    target = symmetric_form(restrict(forms[:, 0], dual))
    assert source.det() != 0 and target.det() != 0
    square = quotient.row_join(z).inv()*cartan.coordinates(Z**2)
    line = square[:7, 0]
    functional = z.T*gram*quotient
    assert (functional*line)[0] == 3
    assert dual*functional.T == z
    product = target*source
    scalar = s.trace(product)/10
    assert scalar != 0
    assert product == scalar*(s.eye(7)+line*functional)
    assert source*target == scalar*(s.eye(7)+functional.T*line.T)
    print('Rational common support: both 7-dimensional symmetric forms '
          'nondegenerate; product eigenvalues kappa and 4*kappa '
          '(multiplicities 6,1); distinguished lines [Z^2] and Z: PASS')
    return source, target


def check_diagonal_and_all_parameters(forms):
    w = s.symbols('w')
    modulus = w*w+w+1

    def reduce(value):
        return s.rem(s.expand(value), modulus, w)

    def zero(matrix):
        assert all(reduce(v) == 0 for v in matrix), matrix

    d = 2*w+1  # w-w^2 in QQ[w]/(w^2+w+1).
    Z = s.diag(1, w, -w-1)
    U = [E(0, 1), E(1, 2), E(2, 0)]
    V = [E(1, 0), E(2, 1), E(0, 2)]
    L = s.diag(-w-1, 1, w)
    zero(L**3-s.eye(3))
    assert reduce(d*d+3) == 0 and reduce(L.det()-1) == 0
    tau = forms[:, 0]-d*forms[:, 1+cartan.MONOMIALS.index((1, 1, 1))]
    zero(cartan.contraction(Z)*tau)
    square = (Z**2).applyfunc(reduce)
    quotient = s.Matrix.hstack(*(cartan.coordinates(x)
                                for x in [square]+U+V))
    support = s.Matrix.hstack(*(cartan.coordinates(x)
                               for x in [Z]+U+V))
    source = {k: reduce(v) for k, v in restrict(tau, quotient).items()}
    target = {k: reduce(v) for k, v in restrict(forms[:, 0], support).items()}
    expected_source = {(0, i+1, i+4): reduce(-2*d*L[i, i]**2)
                       for i in range(3)}
    expected_source.update({(1, 2, 3): 1-d, (4, 5, 6): -1-d})
    expected_target = {(0, i+1, i+4): reduce(d*L[i, i])
                       for i in range(3)}
    expected_target.update({(1, 2, 3): 1, (4, 5, 6): -1})
    for key in set(source).union(expected_source):
        assert reduce(source.get(key, 0)-expected_source.get(key, 0)) == 0
    for key in set(target).union(expected_target):
        assert reduce(target.get(key, 0)-expected_target.get(key, 0)) == 0
    source_six = {(0, 1, 2): 1-d, (3, 4, 5): -1-d}
    target_six = {(0, 1, 2): 1, (3, 4, 5): -1}
    signature = s.diag(1, 1, 1, -1, -1, -1)
    zero(six_endomorphism(source_six)+4*signature)
    zero(six_endomorphism(target_six)+signature)
    print('All diagonal three-form coefficients and 6-dimensional '
          'endomorphisms: exactly the two complementary root triples: PASS')

    a = s.symbols('a', nonzero=True)
    P = s.Matrix(3, 3, s.symbols('p0:9'))
    determinant = P.det()
    # Q=Qnumerator/det(P).  L^{-1}=L^2, so all checks are polynomial.
    Qnumerator = a*a*L**2*P.adjugate().T*L**2
    D = d*L
    expected = determinant*a*a*d*L**2
    zero(P.T*D*Qnumerator-expected)
    zero(P*D*Qnumerator.T-expected)
    delta = -a**3*(1-d)/2
    delta_opposite = -a**3*(1+d)/2
    assert reduce(delta*delta_opposite-a**6) == 0
    c = a**3/2
    assert reduce(-delta-c*(1-d)) == 0
    assert reduce(delta_opposite+c*(1+d)) == 0
    zero(-a*a*a*d*L**2-c*(-2*d*L**2))
    print('Arbitrary invertible 3-by-3 P and a!=0: universal pairings '
          'for R and its trace transpose; determinant and both volume '
          'conditions under det(P)=-a^3(1-d)/2: PASS')


def main():
    forms = cartan.threeform_space()
    check_rational_metrics(forms)
    check_diagonal_and_all_parameters(forms)
    print('PASS: necessary GL(3) normal form for rank seven, equivalent to '
          'both Cartan-pullback conditions after fixing the supports. '
          'Full Jacobi equations and component membership remain separate.')


if __name__ == '__main__':
    main()
