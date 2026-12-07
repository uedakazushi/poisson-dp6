"""Constant-determinant affine-linear symmetric 3-by-3 pencils.

2026-12-07 / v0.31. Exact identities for the elementary simultaneous
normal-form lemma. Its exhaustive linear-space argument is in the paper.
"""
import sympy as s


def zero(items):
    assert all(s.expand(x) == 0 for x in items)


def main():
    N = s.Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
    J = s.Matrix([[0, 0, 1], [0, 1, 0], [1, 0, 0]])
    h, j, k, p, r, t = s.symbols('h j k p r t')
    B = s.Matrix([[h, j, k], [p, -2*h, j], [r, p, h]])
    zero(J*B-B.T*J)
    assert s.trace(B) == 0
    assert s.trace(N*B) == 2*p
    assert s.trace(N*N*B) == r
    assert s.expand(s.trace(B*B)) == 6*h*h+4*j*p+2*k*r
    assert s.expand(s.trace((N+t*B)**2)).coeff(t, 1) == 4*p
    assert s.expand(s.trace((N+t*B)**3)).coeff(t, 1) == 3*r
    zero(B.subs({h: 0, p: 0, r: 0})-j*N-k*N*N)
    print('Every nilpotent selfadjoint pencil containing N lies in <N,N^2>: PASS')

    alpha, beta, gamma, aa, bb, cc = s.symbols('alpha beta gamma aa bb cc')
    Q = s.Matrix([[0, 0, alpha], [0, alpha, beta], [alpha, beta, gamma]])
    C = aa*s.eye(3)+bb*N+cc*N*N
    changed = s.expand(C.T*Q*C)
    assert changed[0, 2] == aa*aa*alpha
    assert changed[1, 2] == aa*aa*beta+2*aa*alpha*bb
    assert s.expand(changed[2, 2]-(aa*aa*gamma+2*aa*bb*beta+alpha*(bb*bb+2*aa*cc))) == 0
    # Choose aa with aa^2 alpha=1, then solve successively for bb and cc.
    bsol = -aa*beta/(2*alpha)
    csol = s.cancel(-(aa*aa*gamma+2*aa*bsol*beta+alpha*bsol*bsol)/(2*aa*alpha))
    wanted = (aa*aa*alpha)*J
    assert all(s.cancel(x) == 0 for x in (changed.subs({bb: bsol, cc: csol}, simultaneous=True)-wanted))
    print('Selfadjoint Jordan chains admit the stated constant congruence normalization: PASS')

    u, v = s.symbols('u v')
    normal = J*(s.eye(3)+u*N+v*N*N)
    assert normal == s.Matrix([[0, 0, 1], [0, 1, u], [1, u, v]])
    assert normal.det() == -1
    y0, y1, y2 = s.symbols('y0 y1 y2')
    y = s.Matrix([y0, y1, y2])
    q = (y.T*normal*y)[0]
    assert s.expand(q) == 2*y0*y2+y1*y1+2*u*y1*y2+v*y2*y2
    assert [s.diff(q,z).subs({y0:1,y1:0,y2:0}) for z in y] == [0,0,2]
    print('Universal determinant, fixed isotropic point and fixed tangent line: PASS')


if __name__ == '__main__':
    main()
