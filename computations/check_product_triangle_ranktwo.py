"""Exact certificates for a 19-dimensional rank-two component on P2 x P2.

Place beside check_product.py. Standard Python only. All brackets, Pfaffians,
and Jacobian/family kernel inclusions are integral identities. Modular minors
certify the needed rank lower bounds; JD=0 supplies the opposite bounds.
"""
from itertools import combinations
import check_product as p


def triangle_family():
    """Basis order is p,q,r,s,t,kappa, for Q(b)=p+q*b+r*b*b."""
    pure=lambda i,j: {(0,1):p.cubic_polynomial((i,j),0)}
    by={(2,3):p.cubic_polynomial((1,1),2)}
    return [
        p.sum_objects([(1,pure(1,0)),(1,p.wedge(p.VX[3],p.VY[0]))]),
        p.sum_objects([(1,pure(1,1)),(1,p.wedge(p.VX[1],p.VY[0]))]),
        p.sum_objects([(1,pure(1,2)),(1,p.wedge(p.VX[7],p.VY[0]))]),
        p.sum_objects([(1,by),(-1,p.wedge(p.VX[0],p.VY[1]))]),
        p.sum_objects([(-1,p.wedge(p.VX[0],p.VY[0]))]),
        p.sum_objects([(1,p.wedge(p.VX[4],p.VY[2])),
                       (1,p.wedge(p.VX[2],p.VY[4]))])]


def pfaffian(pi):
    return p.add(p.add(p.mul(pi.get((0,1),{}),pi.get((2,3),{})),
                        p.mul(pi.get((0,2),{}),pi.get((1,3),{})),-1),
                 p.mul(pi.get((0,3),{}),pi.get((1,2),{})))


def swap_factors(pi):
    result={}; perm=(2,3,0,1)
    for (i,j),poly in pi.items():
        ii,jj=perm[i],perm[j];sign=1
        if ii>jj:ii,jj,sign=jj,ii,-1
        result[ii,jj]={tuple(e[2:]+e[:2]):sign*v for e,v in poly.items()}
    return result


def bracket(v,w):
    out={}
    for i in range(4):
        poly={}
        for j in range(4):
            poly=p.add(poly,p.mul(v.get(j,{}),p.deriv(w.get(i,{}),j)))
            poly=p.add(poly,p.mul(w.get(j,{}),p.deriv(v.get(i,{}),j)),-1)
        if poly:out[i]=poly
    return out


def check_triangle_boundary():
    """The exceptional toric kernel deforms to the existing E_2 family."""
    h=p.vector_sum([(-1,p.VY[0]),(1,p.VY[1])])
    z=[h,p.VY[2],p.VY[3],p.VY[4],p.VY[5]]
    by={(2,3):p.cubic_polynomial((1,1),2)}
    const={(2,3):p.mon(p.ZERO)}
    scale=p.sum_objects([(1,by),(-1,p.wedge(p.VX[0],h))])
    basis=[scale,const]+[p.wedge(p.VX[i],w) for i in (2,4) for w in z]
    for a in basis:assert not p.jacobi(a)
    for a,b in combinations(basis,2):assert not p.jacobi_derivative(a,b)
    # Cartan degenerations to <d/da, b*d/da> used for h=0. The brackets
    # have degree <=2 in e, so these three exact values prove the identity.
    for e in (0,1,2):
        x1=p.vector_sum([(1,p.VX[2]),(3*e,p.VX[0]),(3*e,p.VX[1])])
        x2=p.vector_sum([(1,p.VX[4]),(-3*e,p.VX[1])])
        assert not bracket(x1,x2)
    # At alpha=1/2,beta=1 the three-dimensional kernel lifts to E_{-1}.
    # Multiply B and h by 2 to keep all coefficients integral. Each family
    # member is affine in e, hence the brackets have degree <=2 in e.
    for e in (0,1,2):
        hminus=p.vector_sum([(1,p.VY[0]),(2,p.VY[1])])
        bminus={(2,3):p.add({k:2*v for k,v in p.cubic_polynomial((1,1),2).items()},
                            p.cubic_polynomial((3,0),2),2*e)}
        zminus=[hminus,p.vector_sum([(1,p.VY[2]),(-2*e,p.VY[5])]),
                p.vector_sum([(1,p.VY[4]),(2*e,p.VY[6])])]
        bs=[p.sum_objects([(1,bminus),(-1,p.wedge(p.VX[0],hminus))])]
        bs += [p.wedge(p.VX[i],w) for i in (2,4) for w in zminus]
        for a in bs:assert not p.jacobi(a)
        for a,b in combinations(bs,2):assert not p.jacobi_derivative(a,b)
    print('triangle boundaries: E_2 and E_{-1} conic smoothings; Cartan degeneration verified')


def main(show=False):
    basis=triangle_family()
    for a in basis:
        assert not p.jacobi(a)
        assert not pfaffian(a)
    for a,b in combinations(basis,2):
        assert not p.jacobi_derivative(a,b)
        assert not pfaffian(p.sum_objects([(1,a),(1,b)]))
    print('six-dimensional family: all Jacobi and rank-two identities verified universally')
    nu=p.sum_objects(zip([0,0,0,1,3,1],basis))
    result=p.analyze('triangle rank-two component at radial boundary',nu,basis,
                      expected=19,show=show)
    print('certificate tuple:',result)
    # The swapped radial point is again in the same linear family.
    assert swap_factors(nu)==p.sum_objects(zip([0,1,0,0,-3,-1],basis))
    general=p.sum_objects(zip([0,1,0,1,3,1],basis))
    co=p.coordinates(general)
    mixed=[co[10+8*i:18+8*i] for i in range(8)]
    assert p.rank_certificate(mixed)[0]==4
    rows=(0,1,2,4);cols=(0,1,2,4)
    minor=[[mixed[i][j] for j in cols] for i in rows]
    assert p.det_mod(minor)==100  # determinant = -1 over Z
    assert co[5]==1 and co[79]==1
    assert all(not co[10+8*i+j] for i in range(8) for j in (3,5,6,7))
    print('factor swap shares a smooth point; generic mixed rank 4, both pure terms nonzero')
    check_triangle_boundary()


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
