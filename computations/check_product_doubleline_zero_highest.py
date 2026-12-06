"""Exact certificate for the varying-image residue branch with A=a, C=D=0.

Place beside check_product.py, check_product_net.py, and
check_product_tripleline_kernel.py.  The residue-pencil reduction and the
global tangent fields in the fixed-image branch are proved in the text.
This script certifies the full two-parameter solution of the remaining
28-by-16 linear system, all nonlinear equations, and its Gaussian net.
"""
import sympy as s
import check_product as p
import check_product_net as n
from check_product_tripleline_kernel import matrix_unit, coefficients, field, beta, bracket


def main(show=False):
    E=matrix_unit;I=s.eye(3)
    basis=[E(1,1)-I/3,E(2,2)-I/3,E(1,0),E(2,0),
           E(1,2),E(2,1),-E(0,1),-E(0,2)]
    variables=s.symbols('m0:8 e0:8')
    def linear(cs):return sum((c*q for c,q in zip(cs,basis)),s.zeros(3))
    M=linear(variables[:8]);L=linear(variables[8:])
    Y=E(0,0)-I/3;N=E(1,0);X=E(0,2);F=E(1,2)
    equations=[bracket(M,N)+bracket(F,L),
               bracket(M,Y)+bracket(X,L)-N,
               beta(M,N)+beta(F,L)]
    A,rhs=s.linear_eq_to_matrix([s.expand(c) for q in equations for c in q],variables)
    assert A.shape==(28,16)
    mu,nu=s.symbols('mu nu')
    MM=N+mu*F;LL=nu*F
    solution=s.Matrix(coefficients(MM)+coefficients(LL))
    assert A*solution==rhs
    assert solution[[4,12],:]==s.Matrix([mu,nu])
    # Two independent affine solution directions give rank <=14.  The
    # following deterministic minor certifies the opposite inequality.
    rows=(0,2,3,4,5,6,9,11,12,14,15,19,20,21)
    cols=(0,1,2,3,5,6,7,8,9,10,11,13,14,15)
    determinant=A.extract(rows,cols).det()
    assert determinant==-2
    print('Linear system: 28 equations, 16 unknowns, exact rank 14.')
    print('All solutions: M=E10+mu*E12, E=nu*E12.')

    a,b=s.symbols('a b')
    U=X+a*MM+b*F;V=Y+a*LL+b*N
    assert (bracket(U,V)+X-a*N+b*F).applyfunc(s.expand)==s.zeros(3)
    B=s.Matrix([0,-1,-mu,nu,0,0,0,0,0,0])
    assert (beta(U,V)-a*B).applyfunc(s.expand)==s.zeros(10,1)

    matrices=[MM,N,X,Y,F,LL,s.zeros(3),s.zeros(3)]
    mixed=[p.wedge(v,field(m)) for v,m in zip(p.VX,matrices)]
    pure_x={(0,1):p.variable(0)}
    pure_y=p.sum_objects([(c,q) for c,q in zip(B,p.BASIS[74:])])
    point=p.sum_objects([(1,pure_x),(1,pure_y)]+[(1,q) for q in mixed])
    fs=[n.section([0,0,1,0,0,0,0,0,0]),
        n.section([0,0,0,1,0,0,0,0,-1]),
        n.section([0,1,0,0,0,nu,-1,0,-mu])]
    gamma=n.gaussian(fs)
    assert all(s.expand(x-y)==0 for x,y in zip(p.coordinates(point),p.coordinates(gamma)))
    assert all(s.expand(c)==0 for c in p.flat(p.jacobi(point)).values())
    assert all(s.expand(c)==0 for c in n.pfaffian(point).values())
    G=s.Matrix([[0,0,1],[a,0,-b],[-b,1,nu*a-mu*b]])
    assert s.expand(G.det()-a)==0
    assert (G.adjugate()*s.diff(G,a)-I/3-V).applyfunc(s.expand)==s.zeros(3)
    assert (G.adjugate()*s.diff(G,b)+U).applyfunc(s.expand)==s.zeros(3)
    print('Universal flatness, Jacobi, and rank-two identities verified over Q[mu,nu].')
    print('Exact Gaussian net: (d, a-b*d, c-b+nu*a*d-mu*b*d); det G=a.')
    print('Pure second component: B=d*(nu*d**2-mu*d-1).')
    if show:
        print('Minor rows:',rows);print('Minor columns:',cols)
        print('Exact minor determinant:',determinant)
        print('G:',G)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
