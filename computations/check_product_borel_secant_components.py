"""Two 17-dimensional components with four-dimensional solvable supports.

Standard Python only. Universal Jacobi and Pfaffian identities are checked
exactly. Modular minors certify full Poisson tangent and actual orbit ranks.
"""
from fractions import Fraction
import check_product as p
from check_product_net import pfaffian


def scale(poly,v):return {i:p.mul(poly,c)for i,c in v.items()}


def family_parts():
    a,b,c,d=[p.variable(i)for i in range(4)]
    one=p.mon(p.ZERO)
    A=p.add(p.mul(a,b),one,-1)
    B=p.add(one,p.mul(c,d),2)
    hx=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1])])
    hy=p.vector_sum([(1,p.VY[0]),(-1,p.VY[1])])
    pi=p.sum_objects([(1,{(0,1):A}),(1,{(2,3):B}),
          (1,p.wedge(hx,hy)),(1,p.wedge(p.VX[4],p.VY[3]))])
    q=p.sum_objects([(-1,p.wedge(p.VX[2],p.VY[5])),
                    (1,p.wedge(p.VX[3],p.vector_sum([(1,p.VY[3]),(1,p.VY[6])])) )])
    return pi,q


def family(t):
    pi,q=family_parts()
    return p.sum_objects([(1,pi),(t,q)])


def swap(pi):
    answer={}
    for (i,j),terms in pi.items():
        ii,jj=(i+2)%4,(j+2)%4
        sign=1
        if ii>jj:ii,jj=jj,ii;sign=-1
        answer[ii,jj]={e[2:]+e[:2]:sign*c for e,c in terms.items()}
    p.coordinates(answer)
    return answer


def comm(A,B):
    return [[sum(A[i][k]*B[k][j]-B[i][k]*A[k][j]for k in range(3))
             for j in range(3)]for i in range(3)]


def support_check():
    H=[[0,0,0],[0,1,0],[0,0,-1]]
    def unit(i,j,c=1):
        M=[[0]*3 for _ in range(3)];M[i][j]=c;return M
    L1,L2,Lz=unit(1,2),unit(2,0),unit(1,0)
    R1,R2,Rz=unit(2,0),unit(0,1,-1),unit(2,1,-1)
    for M,w in ((L1,2),(L2,-1),(Lz,1),(R1,-1),(R2,-1),(Rz,-2)):
        assert comm(H,M)==[[w*x for x in row]for row in M]
    assert comm(L1,L2)==Lz and comm(R1,R2)==Rz
    zero=[[0]*3 for _ in range(3)]
    for U,V in ((L1,Lz),(L2,Lz),(R1,Rz),(R2,Rz)):
        assert comm(U,V)==zero
    print('Heisenberg nilradicals: quotient weights (2,-1) on x, (-1,-1) on y.')


def r0_parts():
    a,b,c,d=[p.variable(i)for i in range(4)]
    A=p.add(p.mul(a,b),p.mon(p.ZERO),-1)
    B=p.add(p.mul(p.mul(c,c),c),p.mul(c,d),-Fraction(1,2))
    m=p.vector_sum([(1,p.VY[0]),(2,p.VY[1])])
    n=p.vector_sum([(-2,p.VY[6])])
    U=p.vector_sum([(-1,scale(a,m)),(-1,scale(p.add(p.mon(p.ZERO,2),p.mul(a,b),-1),n))])
    V=p.vector_sum([(1,scale(b,m)),(1,scale(p.mul(b,b),n))])
    pi=p.sum_objects([(2,{(0,1):A}),(2,{(2,3):B}),
                     (1,p.wedge(p.VX[2],U)),(1,p.wedge(p.VX[3],V))])
    q=p.sum_objects([(-1,p.BASIS[29]),(2,p.BASIS[47])])
    return pi,q


def monomial_change(pi,forward,inverse):
    """Push a bivector through an invertible monomial rational map.

    The map may permute the factors. Sparse Laurent polynomials suffice.
    """
    J=[[p.deriv(row,i)for i in range(4)]for row in forward]
    pulled={}
    for i,j in p.PAIRS:
        result={}
        for k,l in p.PAIRS:
            coefficient=p.add(p.mul(J[i][k],J[j][l]),p.mul(J[i][l],J[j][k]),-1)
            result=p.add(result,p.mul(coefficient,pi.get((k,l),{})))
        changed={}
        for ex,co in result.items():
            ee=[0]*4;cc=co
            for power,poly in zip(ex,inverse):
                assert len(poly)==1
                mon,value=next(iter(poly.items()))
                cc*=Fraction(value)**power
                ee=[z+power*w for z,w in zip(ee,mon)]
            changed=p.add(changed,p.mon(ee,cc))
        if changed:pulled[i,j]=changed
    return pulled


def r0_identity():
    pi,q=r0_parts()
    assert not p.jacobi(pi) and not p.jacobi(q) and not p.jacobi_derivative(pi,q)
    # (A,B,C,D)=(d/c,1/(2c),b,-a/2), with overall scalar -1.
    fwd=[p.mon((0,0,-1,1)),p.mon((0,0,-1,0),Fraction(1,2)),
         p.variable(1),p.mon((1,0,0,0),Fraction(-1,2))]
    inv=[p.mon((0,0,0,1),Fraction(-2)),p.variable(2),
         p.mon((0,-1,0,0),Fraction(1,2)),p.mon((1,-1,0,0),Fraction(1,2))]
    transformed=monomial_change(p.sum_objects([(1,pi),(1,q)]),fwd,inv)
    assert p.sum_objects([(-1,transformed)])==family(1)
    print('The resonant r=0 logarithmic point is on the swapped component: exact projective change verified.')


def semisimple_boundaries():
    """Two more boundary points, including exact maps to the open B_y orbit."""
    row3={0:-2,5:2,10:-1,11:-2,18:1,19:2,29:4,32:2,47:-4,72:-1,79:-1}
    row4={0:-2,5:2,10:-1,11:1,18:1,19:-1,29:2,69:-1,74:2,79:-1}
    pi3=p.sum_objects((v,p.BASIS[i])for i,v in row3.items())
    pi4=p.sum_objects((v,p.BASIS[i])for i,v in row4.items())
    d3=p.BASIS[83]
    d4=p.sum_objects([(1,p.BASIS[30]),(1,p.BASIS[44])])
    for pi,delta in ((pi3,d3),(pi4,d4)):
        assert not p.jacobi(pi) and not p.jacobi(delta)
        assert not p.jacobi_derivative(pi,delta)
    fwd3=[p.variable(1),p.mon((1,0,0,0),Fraction(-1,2)),
          p.mon((0,0,-1,1),Fraction(-1,2)),p.mon((0,0,-1,0))]
    inv3=[p.mon((0,1,0,0),-2),p.variable(0),
          p.mon((0,0,0,-1)),p.mon((0,0,1,-1),-2)]
    fwd4=[p.variable(1),p.mon((1,0,0,0),Fraction(-1,2)),
          p.mon((0,0,1,0),Fraction(-1,2)),p.mon((0,0,0,1),-1)]
    inv4=[p.mon((0,1,0,0),-2),p.variable(0),
          p.mon((0,0,1,0),-2),p.mon((0,0,0,1),-1)]
    for n,pi,delta,t,fwd,inv in ((3,pi3,d3,-2,fwd3,inv3),
                               (4,pi4,d4,-4,fwd4,inv4)):
        transformed=monomial_change(p.sum_objects([(1,pi),(t,delta)]),fwd,inv)
        assert p.sum_objects([(-1,transformed)])==swap(family(1))
        cert=p.analyze('B_y semisimple boundary '+str(n),pi,[pi,delta],17)
        assert cert[:2]==(67,17)
    print('Both semisimple slice boundary pencils lie on B_y by exact projective maps.')


def main(show=False):
    pi,q=family_parts()
    assert not p.jacobi(pi) and not p.jacobi(q) and not p.jacobi_derivative(pi,q)
    z=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1]),(2,p.VY[0]),(-2,p.VY[1])])
    assert not p.lie_derivative(z,pi)
    assert p.lie_derivative(z,q)==p.sum_objects([(3,q)])
    # Both sides are quadratic in t, so the three values certify every coefficient.
    a,b,c,d=[p.variable(i)for i in range(4)]
    B=p.add(p.mon(p.ZERO),p.mul(c,d),2)
    for t in (0,1,2):
        u=p.add(b,c,-t)
        expected=p.add(p.mul(B,p.add(p.mul(a,u),p.mon(p.ZERO),-1)),p.mul(c,p.mul(u,u)),-1)
        assert pfaffian(family(t))==expected
    assert p.analyze('B_x boundary t0',pi,[pi,q],expected=17,show=show)==(67,17,30,8)
    assert p.rank_certificate(p.parameter_matrix(pi,[pi]))[0]==16
    pt=family(1)
    result=p.analyze('B_x open orbit t1',pt,[pt],expected=17,show=show)
    assert result[:2]==(67,17)
    co=p.coordinates(pt);mixed=[co[10+8*i:18+8*i]for i in range(8)]
    cert=p.rank_certificate(mixed)
    assert cert[0]==4 and cert[3]==1
    reverse=swap(pt)
    assert p.analyze('B_y open orbit',reverse,[reverse],expected=17,show=show)[:2]==(67,17)
    assert pfaffian(pt)
    support_check();r0_identity();semisimple_boundaries()
    print('Full schemes smooth at t0 and t1; mixed rank 4; pure cubics conic + secant.')
    print('Pfaffian = (1+2cd)(a(b-tc)-1)-c(b-tc)^2, universally in t.')

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
