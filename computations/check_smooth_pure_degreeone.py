"""Universal origin identities excluding degree-one gauges for A=0.

Uses eighteen independent matrix coefficients over QQ.  The geometric
degree bound and the reducibility argument are proved in the accompanying
Japanese TeX section; this file certifies the only coefficient reduction.
"""
import sympy as s


def main():
    L = s.Matrix(3, 3, s.symbols('l0:9'))
    G = s.Matrix(3, 3, s.symbols('g0:9'))
    z = s.Matrix(s.symbols('z0:3'))
    I = s.eye(3)

    def beta(P, Q):
        return s.det(s.Matrix.hstack(z, P*z, Q*z))

    K = L*G-G*L
    U, V = G, -L
    Uc = (s.trace(L)*I-L)*G
    Ud = (s.trace(G)*I-G)*G
    Vc = -(s.trace(L)*I-L)*L
    Vd = -(s.trace(G)*I-G)*L
    assert s.expand(beta(U, Uc)+beta(V, Ud)+beta(G, K)) == 0
    assert s.expand(beta(U, Vc)+beta(V, Vd)-beta(L, K)) == 0
    assert s.expand(s.trace(G)*beta(L, G)-beta(G*L, G)-beta(L, G*G)) == 0
    print('All three identities hold over QQ[l0,...,l8,g0,...,g8,z0,z1,z2].')
    print('The two remaining Jacobi equations imply beta(L,[L,G])=beta(G,[L,G])=0.')


if __name__ == '__main__':
    main()
