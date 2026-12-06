"""Exact local rank-two exhaustion at the stable triple-line net.

Place beside check_product.py and check_product_net.py.  SymPy is used only
for the exact full-Jacobi nullspace, which has dimension 26.  The main local
rank-two certificate uses integer J_aug D = 0 and modular nonzero minors.
"""
import sympy as s
import check_product as p
import check_product_net as n


def main(show=False):
    fs=[p.add(n.BILINEAR[0],n.BILINEAR[4]),
        p.add(p.add(n.BILINEAR[1],n.BILINEAR[5]),n.BILINEAR[6]),
        p.add(n.BILINEAR[2],n.BILINEAR[7],-1)]
    point=n.gaussian(fs)
    assert not p.jacobi(point) and not n.pfaffian(point)
    co=p.coordinates(point)
    assert co[:10]==[1]+[0]*9 and co[74:]==[0]*9+[1]
    J=p.derivative_matrix(point)
    assert len(s.Matrix(J).nullspace())==26
    assert p.rank_certificate(J)[0]==58
    # The 100 coefficient rows of O(3,3), including zero derivative rows.
    exponents=[(i,j,k,l) for i,j in p.MONOMS for k,l in p.MONOMS]
    columns=[p.add(n.pfaffian(p.sum_objects([(1,point),(1,q)])),
                   n.pfaffian(q),-1) for q in p.BASIS]
    JP=J+[[col.get(e,0) for col in columns] for e in exponents]
    params=[]
    for i in range(3):
        for mono in n.BILINEAR:
            ff=fs[:];ff[i]=mono;params.append(n.gaussian(ff))
    D=p.columns_to_matrix([p.coordinates(v) for v in params])
    assert p.annihilates(JP,D)
    rj=p.rank_certificate(JP);rd=p.rank_certificate(D)
    assert (rj[0],rd[0],rj[3],rd[3])==(65,19,80,85)
    tangent=n.coefficient_matrix([p.flat(n.vector_bivector(v,point)) for v in p.V])
    rt=p.rank_certificate(tangent)
    assert rt[0]==16 and rt[3]==2
    print('Stable triple-line net: full Jacobi rank 58, tangent dimension 26.')
    print('Rank-two Jacobi+Pfaffian differential rank 65; net differential rank 19; JD=0 over Z.')
    print('Minor residues mod101: augmented J=80, net D=85, global tangent field map=2.')
    if show:
        for label,cert in [('Jacobi+Pfaffian',rj),('net differential',rd),('global tangent fields',rt)]:
            print(label,cert)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
