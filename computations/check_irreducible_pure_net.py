#!/usr/bin/env python3
"""Exact symbolic checks supporting the v0.14 irreducible-pure theorem.

This checks the finite coefficient calculations only; topology, analytic
continuation and the Smith-form argument are proved in the TeX source.
Dependency: sympy.  Run: python check_irreducible_pure_net.py
"""

import json
import sympy as s


def cubic_stabilizer(f):
    a, b = s.symbols("a b")
    basis = [(a, 0), (0, b), (1, 0), (0, 1), (b, 0),
             (0, a), (a*a, a*b), (a*b, b*b)]
    coeff = s.symbols("z0:8")
    eigen = s.symbols("eigen")
    za = sum(c*x for c, (x, y) in zip(coeff, basis))
    zb = sum(c*y for c, (x, y) in zip(coeff, basis))
    expr = s.expand(za*s.diff(f, a) + zb*s.diff(f, b)
                    - f*(s.diff(za, a)+s.diff(zb, b)) - eigen*f)
    mat, rhs = s.linear_eq_to_matrix(s.Poly(expr, a, b).coeffs(),
                                    (*coeff, eigen))
    assert rhs == s.zeros(rhs.rows, 1)
    return mat.nullspace()


def main():
    y1, y2, y3 = s.symbols("y1 y2 y3")
    y = s.Matrix([y1, y2, y3])
    a, b, c, e = s.symbols("a b c e")
    q = s.zeros(3)
    q[0, 1] = 1
    p = s.Matrix([[a, b, c], [0, a-1, 0], [0, e, 1-2*a]])
    assert p*q-q*p == q
    det_rank_one = s.expand(s.Matrix.hstack(y, p*y, q*y).det())
    assert s.expand(det_rank_one - e*y2**3 - (2-3*a)*y2**2*y3) == 0
    p_special = p.subs({a: s.Rational(2, 3), e: 0})
    lam = s.symbols("lambda")
    assert s.expand(p_special.charpoly(lam).as_expr()
                    - (3*lam-2)*(3*lam+1)**2/27) == 0

    q_regular = s.Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
    p_regular = s.diag(1, 0, -1)+b*q_regular+c*q_regular**2
    assert p_regular*q_regular-q_regular*p_regular == q_regular
    det_regular = s.expand(s.Matrix.hstack(
        y, p_regular*y, q_regular*y).det())
    assert det_regular == 2*y1*y3**2-y2**2*y3+c*y3**3

    x, z = s.symbols("a b")
    node_kernel = cubic_stabilizer(z*z-x*x-x*x*x)
    cusp_kernel = cubic_stabilizer(z*z-x*x*x)
    smooth_kernel = cubic_stabilizer(1+x*x*x+z*z*z)
    assert node_kernel == []
    assert smooth_kernel == []
    assert cusp_kernel == [s.Matrix([2, 3, 0, 0, 0, 0, 0, 0, 1])]
    f = z*z-x*x*x
    alpha_a, alpha_b = -3*z/f, 2*x/f
    dalpha = s.factor(s.diff(alpha_b, x)-s.diff(alpha_a, z))
    assert s.cancel(dalpha + 1/f) == 0

    result = {
        "rank_one_residue_determinant": str(det_rank_one),
        "regular_nilpotent_residue_determinant": str(det_regular),
        "rank_one_residue_eigenvalues": ["2/3", "-1/3", "-1/3"],
        "node_projective_stabilizer_dimension": 0,
        "smooth_fermat_projective_stabilizer_dimension": 0,
        "cusp_projective_stabilizer_generator": [2, 3, 0, 0, 0, 0, 0, 0],
        "cusp_bivector_eigenvalue": 1,
        "cusp_log_form_derivative": str(dalpha),
        "result": "all exact checks passed",
    }
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
