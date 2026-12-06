"""Two additional 16-dimensional components with solvable rank-three supports.

2026-12-06 / v0.21. Standard library only, apart from existing project
helpers. Exact Jacobi and J D identities plus nonzero minors modulo 101.
"""
import check_product as p
from check_product_net import pfaffian
from check_product_translation_components import swap,mm,comm


def point():
    a,b,c,d=[p.variable(i) for i in range(4)]
    one=p.mon(p.ZERO)
    f=p.add(p.mul(a,b),one,-1)
    H=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1])])
    K=p.vector_sum([(1,p.VY[0]),(3,p.VY[1])])
    E=p.vector_sum([(2,p.VX[2]),(-1,p.VX[7])])
    F=p.VX[4]
    N=p.VY[6]
    P=p.VY[5]
    pi=p.sum_objects([(2,{(0,1):f}),(-2,{(2,3):p.mul(c,d)}),
                     (-1,p.wedge(H,K)),(1,p.wedge(E,N)),(2,p.wedge(F,P))])
    q=p.add(p.mul(b,c),one,-1)
    r=p.add(p.mul(f,d),p.mul(p.mul(b,b),c),-1)
    # r = 2*(ab-1)*d - b^2*c.
    r=p.add(p.mul(f,d),r)
    expected={ex:2*v for ex,v in p.mul(p.mul(c,q),r).items()}
    assert pfaffian(pi)==expected
    symmetry=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1]),(1,p.VY[0]),(-1,p.VY[1])])
    assert not p.lie_derivative(symmetry,pi)
    return pi


def support_check():
    H=[[0,0,0],[0,1,0],[0,0,-1]]
    K=[[0,0,0],[0,1,0],[0,0,3]]
    E=[[0,0,1],[2,0,0],[0,0,0]]
    F=[[0,0,0],[0,0,1],[0,0,0]]
    N=[[0,-1,0],[0,0,0],[0,0,0]]
    P=[[0,0,0],[0,0,0],[0,1,0]]
    zero=[[0]*3 for _ in range(3)]
    assert comm(H,E)==E
    assert comm(H,F)==[[2*v for v in row] for row in F]
    assert comm(E,F)==zero
    assert comm(K,N)==[[-v for v in row] for row in N]
    assert comm(K,P)==[[2*v for v in row] for row in P]
    assert comm(N,P)==zero
    assert mm(E,E)==[[2*v for v in row] for row in F]
    assert mm(mm(E,E),E)==zero
    assert mm(N,N)==zero and mm(P,P)==zero and mm(N,P)==zero and mm(P,N)==zero
    assert p.rank_certificate(E)[0]==2
    assert p.rank_certificate([[v for row in M for v in row] for M in [H,E,F]])[0]==3
    assert p.rank_certificate([[v for row in M for v in row] for M in [K,N,P]])[0]==3
    print('Both mixed supports are solvable; quotient weights (-1,-2) and (1,-2).')
    print('The x-derived ideal contains a principal nilpotent; all y-derived elements square to zero.')


def main(show=False):
    pi=point()
    assert p.analyze('U_x',pi,[pi],expected=16,show=show)==(68,16,97,1)
    assert p.rank_certificate(p.parameter_matrix(pi,[]))[0]==15
    co=p.coordinates(pi)
    mixed=[co[10+8*i:18+8*i] for i in range(8)]
    assert p.rank_certificate(mixed)[0]==3
    support_check()
    reverse=swap(pi)
    result=p.analyze('U_y',reverse,[reverse],expected=16,show=show)
    assert result[:2]==(68,16)
    assert p.rank_certificate(p.parameter_matrix(reverse,[]))[0]==15
    assert swap(reverse)==pi
    print('U_y certificate:',result)
    print('Pfaffian = 2*c*(b*c-1)*(2*a*b*d-b^2*c-2*d).')
    print('Generic divisor bidegrees: (0,1)+(1,1)+(2,1); reverse for U_y.')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
