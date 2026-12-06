"""Exact linear certificates for the semisimple invariant rank-two slice.

Place beside check_product.py. Standard Python only. The tangent/invariance
constraints have 84 columns and exact rank 73: eleven explicit kernel vectors
supply the upper bound, and a nonzero minor modulo 101 supplies the lower bound.
"""
import check_product as p


def vector_bivector(v,b):
    out={}
    for i,j,k in p.TRIPLES:
        poly=p.add(p.add(p.mul(v.get(i,{}),b.get((j,k),{})),
                         p.mul(v.get(j,{}),b.get((i,k),{})),-1),
                   p.mul(v.get(k,{}),b.get((i,j),{})))
        if poly:out[i,j,k]=poly
    return out


def invariant_basis():
    purex=lambda degree:{(0,1):p.cubic_polynomial((1,degree),0)}
    purey=lambda degree:{(2,3):p.cubic_polynomial((1,degree),2)}
    result=[p.sum_objects([(1,purex(j)),(1,p.wedge(p.VX[i],p.VY[0]))])
            for j,i in enumerate((3,1,7))]
    result += [p.sum_objects([(1,purey(j)),(-1,p.wedge(p.VX[0],p.VY[i]))])
               for j,i in enumerate((3,1,7))]
    result += [p.wedge(p.VX[0],p.VY[0])]
    result += [p.wedge(p.VX[i],p.VY[j]) for i in (2,4) for j in (2,4)]
    return result


def coefficient_matrix(columns):
    keys=sorted(set().union(*(set(col) for col in columns)))
    return [[col.get(k,0) for col in columns] for k in keys]


def constraints(z,b):
    out={(0,key,e):value for (key,e),value in p.flat(vector_bivector(z,b)).items()}
    out.update({(1,key,e):value for (key,e),value in p.flat(p.lie_derivative(z,b)).items()})
    return out


def main(show=False):
    z=p.vector_sum([(1,p.VX[0]),(-1,p.VY[0])])
    basis=invariant_basis()
    assert len(basis)==11
    for b in basis:assert not constraints(z,b)
    bm=p.columns_to_matrix([p.coordinates(b) for b in basis])
    assert p.rank_certificate(bm)[0]==11
    cm=coefficient_matrix([constraints(z,b) for b in p.BASIS])
    rc=p.rank_certificate(cm)
    assert rc[0]==73
    print('invariant tangent slice: exact rank 73, kernel dimension 11; minor mod101',rc[3])
    # A concrete point in the eleven-dimensional slice. Every global tangent
    # field lies in the 16-dimensional space H0(T_X)=sl3+sl3.
    point=p.sum_objects(zip([1,2,3,5,7,11,29,13,19,17,23],basis))
    co=p.coordinates(point)
    mixed=[co[10+8*i:18+8*i] for i in range(8)]
    assert p.rank_certificate(mixed)[0]==4
    tm=coefficient_matrix([p.flat(vector_bivector(v,point)) for v in p.V])
    rt=p.rank_certificate(tm)
    assert rt[0]==15 and not vector_bivector(z,point)
    print('general slice point: mixed rank 4; global tangent fields dimension 1; minor mod101',rt[3])
    sm=coefficient_matrix([p.flat(p.lie_derivative(v,point)) for v in p.V])
    rs=p.rank_certificate(sm)
    assert rs[0]==15 and not p.lie_derivative(z,point)
    print('infinitesimal Poisson stabilizer dimension 1; minor mod101',rs[3])
    if show:
        print('constraint minor rows:',rc[1]);print('constraint minor columns:',rc[2])
        print('tangent minor rows:',rt[1]);print('tangent minor columns:',rt[2])
        print('stabilizer minor rows:',rs[1]);print('stabilizer minor columns:',rs[2])


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
