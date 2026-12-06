"""Two 16-dimensional components with solvable translation supports.

2026-12-06 / v0.21. Only the Python standard library and the existing
check_product.py / check_product_net.py are required. The full Jacobi
identity and J D = 0 are checked exactly over the integers. Nonzero
minors modulo 101 certify the complementary ranks 68 and 16.
"""
import check_product as p
from check_product_net import pfaffian


def point():
    a,b,c,d=[p.variable(i) for i in range(4)]
    one=p.mon(p.ZERO)
    f=p.add(p.mul(a,b),one,-1)
    g=p.mul(c,d)
    hx=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1])])
    ey=p.vector_sum([(1,p.VY[0]),(1,p.VY[1])])
    hy=p.vector_sum([(1,p.VY[0]),(-1,p.VY[1])])
    pi=p.sum_objects([(1,{(0,1):f}),(-1,{(2,3):g}),
                     (-1,p.wedge(hx,ey)),
                     (1,p.wedge(p.VX[2],p.VY[3])),
                     (1,p.wedge(p.VX[3],p.VY[2]))])
    expected=p.add(p.mul(f,g),p.mul(a,d),1)
    expected=p.add(expected,p.mul(b,c),-1)
    expected=p.add(expected,one,-1)
    expected={e:-co for e,co in expected.items()}
    assert pfaffian(pi)==expected
    assert not p.lie_derivative(p.vector_sum([(1,hx),(1,hy)]),pi)
    return pi


def swap(pi):
    answer={}
    for (i,j),terms in pi.items():
        ii,jj=(i+2)%4,(j+2)%4
        sign=1
        if ii>jj:
            ii,jj=jj,ii
            sign=-1
        answer[ii,jj]={e[2:]+e[:2]:sign*co for e,co in terms.items()}
    p.coordinates(answer)
    return answer


def mm(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def comm(A,B):
    AB,BA=mm(A,B),mm(B,A)
    return [[AB[i][j]-BA[i][j] for j in range(3)] for i in range(3)]


def support_check():
    H=[[0,0,0],[0,1,0],[0,0,-1]]
    E=[[0,0,0],[0,1,0],[0,0,1]]
    N1=[[0,0,0],[1,0,0],[0,0,0]]
    N2=[[0,0,0],[0,0,0],[1,0,0]]
    zero=[[0]*3 for _ in range(3)]
    assert comm(H,N1)==N1
    assert comm(H,N2)==[[-v for v in row] for row in N2]
    assert comm(E,N1)==N1 and comm(E,N2)==N2
    assert comm(N1,N2)==zero
    assert mm(N1,N1)==zero and mm(N2,N2)==zero
    assert p.rank_certificate([[v for row in M for v in row] for M in [H,N1,N2]])[0]==3
    assert p.rank_certificate([[v for row in M for v in row] for M in [E,N1,N2]])[0]==3
    print('Both intrinsic mixed supports are solvable of dimension 3.')
    print('Their two-dimensional derived ideals are abelian; quotient weights are (-1,1) and (-1,-1).')


def main(show=False):
    pi=point()
    assert p.analyze('T_x',pi,[pi],expected=16,show=show)==(68,16,70,100)
    assert p.rank_certificate(p.parameter_matrix(pi,[]))[0]==15
    co=p.coordinates(pi)
    mixed=[co[10+8*i:18+8*i] for i in range(8)]
    cm=p.rank_certificate(mixed)
    assert cm[0]==3
    support_check()
    reverse=swap(pi)
    result=p.analyze('T_y',reverse,[reverse],expected=16,show=show)
    assert result[:2]==(68,16)
    assert p.rank_certificate(p.parameter_matrix(reverse,[]))[0]==15
    assert swap(reverse)==pi
    assert pfaffian(pi) and pfaffian(reverse)
    print('T_y certificate:',result)
    print('Pfaffian = -a*b*c*d+c*d-a*d+b*c+1; mixed rank 3; mixed minor mod101:',cm[3])
    print('Pure cubic types for T_x: conic plus secant / triangle; T_y reverses them.')
    print('Each G orbit has dimension 15; its orbit with scaling is a smooth 16-dimensional component.')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
