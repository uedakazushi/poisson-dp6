"""Three 16-dimensional components with conic--secant pure cubics.

Only standard Python and the existing check_product.py/check_product_net.py
are required. The slice below is an actual Poisson point, not a tangent-only
candidate. All identities are verified over the integers.
2026-12-06 / v0.23.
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

def minimal_minimal_family(parameter=1,constant=1):
    a,b,c,d=[p.variable(i)for i in range(4)]
    f=p.add(p.mul(a,b),p.mon(p.ZERO),-1)
    g=p.add(p.mul(c,d),p.mon(p.ZERO),constant)
    hx=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1])])
    hy=p.vector_sum([(1,p.VY[0]),(-1,p.VY[1])])
    return p.sum_objects([(1,{(0,1):f}),(1,{(2,3):g}),
        (1,p.wedge(hx,hy)),(parameter,p.wedge(p.VX[2],p.VY[3]))])

def signed_permutation_push(pi,permutation,signs):
    """Push under new_coordinate[i] = signs[i]*old_coordinate[permutation[i]]."""
    inverse={old:new for new,old in enumerate(permutation)}
    out={}
    for (i,j),terms in pi.items():
        ni,nj=inverse[i],inverse[j]
        sign=signs[ni]*signs[nj]
        if ni>nj:ni,nj=nj,ni;sign=-sign
        target=out.setdefault((ni,nj),{})
        for exponent,coefficient in terms.items():
            new_exponent=tuple(exponent[k]for k in permutation)
            new_coefficient=sign*coefficient
            for n in range(4):new_coefficient*=signs[n]**new_exponent[n]
            target[new_exponent]=target.get(new_exponent,0)+new_coefficient
    return {ij:{ex:co for ex,co in po.items()if co}for ij,po in out.items()if any(po.values())}

def check_minimal_minimal(show=False):
    base=minimal_minimal_family(0,0)
    parameter=p.wedge(p.VX[2],p.VY[3])
    constant={(2,3):p.mon(p.ZERO)}
    directions=[base,parameter,constant]
    for v in directions:assert not p.jacobi(v)
    for i in range(3):
        for j in range(i):assert not p.jacobi_derivative(directions[i],directions[j])
    pi=minimal_minimal_family()
    result=p.analyze('A_MM',pi,[pi],expected=16,show=show)
    assert result[:2]==(68,16)
    assert p.rank_certificate(p.parameter_matrix(pi,[]))[0]==15
    hx=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1])])
    hy=p.vector_sum([(1,p.VY[0]),(-1,p.VY[1])])
    assert not p.lie_derivative(p.vector_sum([(1,hx),(1,hy)]),pi)
    co=p.coordinates(pi)
    assert p.rank_certificate([co[10+8*i:18+8*i]for i in range(8)])[0]==2
    a,b,c,d=[p.variable(i)for i in range(4)]
    f=p.add(p.mul(a,b),p.mon(p.ZERO),-1)
    for pp,zz in [(0,0),(1,0),(0,1),(1,1),(2,3)]:
        expected=p.add(p.mul(f,p.add(p.mul(c,d),p.mon(p.ZERO),zz)),p.mul(b,c),-pp)
        assert pfaffian(minimal_minimal_family(pp,zz))==expected
    # F(a,b,c,d)=(d,-c,-b,a), followed by multiplication by -1.
    transformed=signed_permutation_push(pi,[3,2,1,0],[1,-1,-1,1])
    assert p.sum_objects([(1,transformed),(1,pi)])=={}
    H=[[0,0,0],[0,1,0],[0,0,-1]]
    Ex=[[0,0,0],[1,0,0],[0,0,0]]
    Ey=[[0,0,0],[0,0,0],[1,0,0]]
    zero=[[0]*3 for _ in range(3)]
    assert comm(H,Ex)==Ex
    assert comm(H,Ey)==[[-v for v in row]for row in Ey]
    assert mm(Ex,Ex)==mm(Ey,Ey)==zero
    assert p.rank_certificate(Ex)[0]==p.rank_certificate(Ey)[0]==1
    print('A_MM: universal two-parameter Jacobi, mixed rank 2, both derived lines minimal; factor swap preserves the component.')
    print('A_MM certificate (J rank, orbit+scale rank, J minor, D minor):',result)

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
    check_minimal_minimal(show)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
