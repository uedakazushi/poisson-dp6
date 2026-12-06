"""Exact finite linear calculation for the one-dimensional leading pencil.

Place beside check_product.py, check_product_net.py and
check_product_tripleline_kernel.py. SymPy is used for symbolic identities.
"""
import sympy as s
import check_product as p
import check_product_net as n
from check_product_tripleline_kernel import matrix_unit as E, coefficients, field, beta, bracket


def main(show=False):
    I = s.eye(3)
    basis = [E(1,1)-I/3, E(2,2)-I/3, E(1,0), E(2,0),
             E(1,2), E(2,1), -E(0,1), -E(0,2)]
    def linear(cs):
        return sum((v*m for v,m in zip(cs,basis)), s.zeros(3))
    C, T = E(1,0), E(1,2)
    pp, qq, rr, hh, zz, tt = s.symbols('p q r h z t')
    Msol = linear([2*hh, hh, pp, rr, qq, 0, 0, 0])
    variables = s.symbols('m0:8 z0:8')
    M, Z = linear(variables[:8]), linear(variables[8:])
    certificates = []
    for aligned in (True, False):
        if aligned:
            equations = list(bracket(C,Z)+bracket(M,T)-2*C)+list(beta(C,Z)+beta(M,T))
            Zsol = linear([-rr-2, rr, zz, 0, tt, 0, 0, hh])
        else:
            equations = list(bracket(Z,C)+bracket(T,M)-2*C)+list(beta(Z,C)+beta(T,M))
            Zsol = linear([2-rr, rr, zz, 0, tt, 0, 0, hh])
        A, b = s.linear_eq_to_matrix(equations, variables)
        solution = s.Matrix(coefficients(Msol)+coefficients(Zsol))
        assert (A*solution-b).applyfunc(s.expand) == s.zeros(19,1)
        parameters = [pp,qq,rr,hh,zz,tt]
        K = solution.jacobian(parameters)
        assert A*K == s.zeros(19,6)
        rc = p.rank_certificate([[int(v) for v in row] for row in A.tolist()])
        rk = p.rank_certificate([[int(v) for v in row] for row in K.tolist()])
        assert rc[0] == 10 and rk[0] == 6
        certificates.append(('aligned' if aligned else 'transverse', rc))
        lower = bracket(Msol,Zsol)-Msol if aligned else bracket(Zsol,Msol)-Msol-T
        assert s.expand(lower[1,1]) == -hh
        if aligned:
            assert s.expand(lower[2,0]+rr*(rr+1)) == 0
            assert s.expand(lower[1,2].subs(hh,0)-qq*(2*rr+1)) == 0
            assert s.expand(lower[1,0].subs(hh,0)-pp*(rr+1)+rr*tt) == 0
            zero = {hh:0,rr:0,qq:0,pp:0}
            nonzero = {hh:0,rr:-1,qq:0,tt:0}
            assert Msol.subs(zero) == s.zeros(3)
            assert lower.subs(nonzero).applyfunc(s.expand) == s.zeros(3)
            assert beta(Msol,Zsol).subs(nonzero) == s.Matrix([zz,-pp,0,0,-1,0,0,0,0,0])
        else:
            assert s.expand(lower[2,0]-rr*(rr-1)) == 0
            assert s.expand(lower[1,2].subs(hh,0)-qq*(1-2*rr)+1) == 0
            assert s.expand(lower[1,0].subs(hh,0)-pp*(1-rr)-rr*tt) == 0
            zero = {hh:0,rr:0,qq:1,pp:0}
            nonzero = {hh:0,rr:1,qq:-1,tt:0}
            assert beta(Zsol,Msol).subs(zero) == s.zeros(10,1)
            assert lower.subs(nonzero).applyfunc(s.expand) == s.zeros(3)
            assert beta(Zsol,Msol).subs(nonzero) == s.Matrix([zz,-pp,1,0,1,0,0,0,0,0])
        print(('aligned' if aligned else 'transverse') +
              ': exact linear rank 10, six-dimensional solution; lower equations split into two explicit branches.')

    # Canonical aligned branch is exactly the known stable mixed-rank-four net.
    a,b,c,d = [p.variable(i) for i in range(4)]
    M = -E(2,0)
    Y = linear([-1,-1,0,0,0,0,0,0])
    matrices = [M,M,s.zeros(3),Y,s.zeros(3),T,C,s.zeros(3)]
    R = p.sum_objects([(1,p.wedge(v,field(m))) for v,m in zip(p.VX,matrices)])
    point = p.sum_objects([(1,{(0,1):a}), (1,R), (1,p.wedge(field(M),field(Y)))])
    assert point == n.gaussian([a,p.add(c,p.mul(a,d)),p.add(b,d)])
    assert not p.jacobi(point) and not n.pfaffian(point)
    print('aligned nonzero branch equals Gaussian net (a,c+ad,b+d) exactly.')
    # Both sides of the Gaussian identity have parameter bidegree at most
    # (1,1): M is affine in p, X is affine in z, and only the middle entry
    # of the net varies. Four exact values therefore certify this identity.
    # Universal Jacobi and Pfaffian vanishing then follow from the Gaussian
    # construction; the checks below are additional checks at these values.
    for pv,zv in [(0,0),(1,0),(0,1),(1,1)]:
        M = pv*C-T+E(2,0)
        X = linear([1,1,zv,0,0,0,0,0])
        matrices = [M+T,M,X,s.zeros(3),s.zeros(3),s.zeros(3),C,s.zeros(3)]
        R = p.sum_objects([(1,p.wedge(v,field(m))) for v,m in zip(p.VX,matrices)])
        point = p.sum_objects([(1,{(0,1):b}), (1,R), (1,p.wedge(field(X),field(M)))])
        middle = p.add(p.add(p.add(c,p.mul(a,d),-1),a,pv),p.mon(p.ZERO,zv))
        assert point == n.gaussian([b,middle,p.add(a,d)])
        assert not p.jacobi(point) and not n.pfaffian(point)
    print('transverse branch equals Gaussian net (b,c-ad+pa+z,a+d); '
          'four evaluations verify its identity of parameter bidegree at most (1,1).')
    if show:
        for name, certificate in certificates:
            print(name, certificate)


if __name__ == '__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
