"""Two 16-dimensional components with conic--secant pure cubics.

Only standard Python and the existing check_product.py/check_product_net.py
are required. The slice below is an actual Poisson point, not a tangent-only
candidate. All identities are verified over the integers.
"""
import check_product as p
from check_product_net import pfaffian

def point():
    a,b,c,d=[p.variable(i)for i in range(4)]
    f=p.add(p.mul(a,b),p.mon(p.ZERO),-1)
    g=p.add(p.mon(p.ZERO),p.mul(c,d),-4)
    hx=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1])])
    hy=p.vector_sum([(1,p.VY[0]),(-1,p.VY[1])])
    ex=p.VX[4]
    ey=p.vector_sum([(2,p.VY[6]),(-1,p.VY[3])])
    pi=p.sum_objects([(1,{(0,1):f}),(1,{(2,3):g}),
                      (1,p.wedge(hx,hy)),(1,p.wedge(ex,ey))])
    assert pfaffian(pi)==p.mul(g,p.add(f,p.mul(p.mul(b,b),c)))
    assert not p.lie_derivative(p.vector_sum([(1,hx),(2,hy)]),pi)
    return pi

def swap(pi):
    answer={}
    for (i,j),terms in pi.items():
        ii,jj=(i+2)%4,(j+2)%4
        sign=1
        if ii>jj:ii,jj=jj,ii;sign=-1
        answer[ii,jj]={e[2:]+e[:2]:sign*c for e,c in terms.items()}
    p.coordinates(answer)
    return answer

def mm(A,B):
    return [[sum(A[i][k]*B[k][j]for k in range(3))for j in range(3)]for i in range(3)]

def comm(A,B):
    AB,BA=mm(A,B),mm(B,A)
    return [[AB[i][j]-BA[i][j]for j in range(3)]for i in range(3)]

def support_check():
    H=[[0,0,0],[0,1,0],[0,0,-1]]
    Em=[[0,0,0],[0,0,1],[0,0,0]]
    Ep=[[0,-2,0],[0,0,0],[-1,0,0]]
    zero=[[0]*3 for _ in range(3)]
    assert comm(H,Em)==[[2*z for z in row]for row in Em]
    assert comm(H,Ep)==[[-z for z in row]for row in Ep]
    assert mm(Em,Em)==zero
    assert mm(Ep,Ep)!=zero and mm(mm(Ep,Ep),Ep)==zero
    assert p.rank_certificate(Em)[0]==1
    assert p.rank_certificate(Ep)[0]==2
    print('Intrinsic derived support lines: minimal nilpotent on x, principal nilpotent on y.')

def main(show=False):
    pi=point()
    assert p.analyze('A_MP',pi,[pi],expected=16,show=show)==(68,16,1,69)
    assert p.rank_certificate(p.parameter_matrix(pi,[]))[0]==15
    co=p.coordinates(pi)
    mixed=[co[10+8*i:18+8*i]for i in range(8)]
    cm=p.rank_certificate(mixed)
    assert cm[0]==2
    assert pfaffian(pi)
    support_check()
    reverse=swap(pi)
    assert p.analyze('A_PM',reverse,[reverse],expected=16,show=show)[:2]==(68,16)
    assert swap(reverse)==pi
    print('Both pure homogeneous cubics are a smooth conic and its secant line.')
    print('Pfaffian = (1-4cd)(ab-1+b^2c); mixed rank 2; mixed minor mod101:',cm[3])
    print('Each orbit with scaling has dimension 16 and is smooth on the full Poisson scheme.')

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
