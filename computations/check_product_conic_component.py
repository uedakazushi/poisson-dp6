"""Exact certificates for the 17-dimensional conic-pair component.

The polynomial two-parameter family is given in the fixed 84-element basis.
All universal Jacobi identities are checked coefficient by coefficient over Z.
Only the standard library and the existing product engine are required.
"""
from itertools import combinations_with_replacement
import check_product as p
from check_product_net import pfaffian


ENTRIES = {
    (0,0): {1:2,7:-1,12:-1,15:-1,20:-2,23:-2,26:1,27:2,
            50:1,51:2,75:2,81:-1},
    (1,0): {5:2,9:-1,30:-1,32:1,54:-1,56:1},
    (0,1): {5:-2,10:-3,11:-3,32:1,41:1,44:1,54:-1,60:1,69:1},
    (2,0): {14:-1,22:-2,33:1,57:1,76:1},
    (1,1): {2:-1,8:-2,14:2,22:-2,42:-2,43:-1,57:2,58:-2,
            59:-1,68:2,76:1},
    (0,2): {2:-1,14:1,22:-1,33:-1,42:-2,43:-1,68:1},
    (2,1): {6:-1,17:-3,46:2,62:2,66:-1,67:1},
    (1,2): {6:-1,17:-3,46:3,62:1,66:-1,67:1},
    (0,3): {46:1},
    (3,1): {49:-1,65:-1,70:2},
    (2,2): {49:-2,65:-1,70:3},
    (1,3): {49:-1,70:1},
}


def family_coefficients():
    return {ij:p.sum_objects((c,p.BASIS[k]) for k,c in row.items())
            for ij,row in ENTRIES.items()}


def family(u,v):
    return p.sum_objects((u**i*v**j,q)
                         for (i,j),q in family_coefficients().items())


def derivatives(u,v):
    pp=family_coefficients()
    return [p.sum_objects((i*u**(i-1)*v**j,q)
                          for (i,j),q in pp.items() if i),
            p.sum_objects((j*u**i*v**(j-1),q)
                          for (i,j),q in pp.items() if j)]


def symmetry_coefficients():
    return {
        (0,0):p.vector_sum([(1,p.VX[2]),(1,p.VX[5]),
                            (1,p.VY[2]),(1,p.VY[5])]),
        (1,0):p.vector_sum([(1,p.VX[0]),(2,p.VX[1])]),
        (0,1):p.vector_sum([(-1,p.VX[0]),(1,p.VX[1])]),
        (1,1):p.vector_sum([(-1,p.VX[4]),(-1,p.VX[6]),(1,p.VY[4])]),
        (0,2):p.vector_sum([(-1,p.VX[4])]),
        (2,0):p.VY[4],
        (2,1):p.vector_sum([(-1,p.VX[7])]),
        (1,2):p.vector_sum([(-1,p.VX[7])]),
    }


def universal_jacobi():
    pp=family_coefficients()
    terms={}
    for ij,kl in combinations_with_replacement(pp,2):
        degree=(ij[0]+kl[0],ij[1]+kl[1])
        bracket=(p.jacobi(pp[ij]) if ij==kl
                 else p.jacobi_derivative(pp[ij],pp[kl]))
        terms[degree]=p.sum_objects([(1,terms.get(degree,{})),(1,bracket)])
    assert all(not q for q in terms.values())
    print('universal Jacobi: every parameter coefficient vanishes over Z')
    symmetries={}
    for ij,z in symmetry_coefficients().items():
        for kl,q in pp.items():
            degree=(ij[0]+kl[0],ij[1]+kl[1])
            symmetries[degree]=p.sum_objects([
                (1,symmetries.get(degree,{})),(1,p.lie_derivative(z,q))])
    assert all(not q for q in symmetries.values())
    print('a nonzero infinitesimal symmetry verified over Z[u,v]')


def pure_formula(u,v):
    a,b,c,d=[p.variable(i) for i in range(4)]
    one=p.mon(p.ZERO)
    # A=-(1+ua)(a^2+2vab+v(u+v)b^2-2b).
    qa=p.add(p.add(p.mul(a,a),p.mul(a,b),2*v),p.mul(b,b),v*(u+v))
    qa=p.add(qa,b,-2)
    aa={e:-k for e,k in p.mul(p.add(one,a,u),qa).items()}
    # B=-c^2+u(u+v)d^2+2d, with the line at infinity understood.
    bb=p.add(p.add({e:-k for e,k in p.mul(c,c).items()},
                   p.mul(d,d),u*(u+v)),d,2)
    return aa,bb


def main(show=False):
    universal_jacobi()
    h=p.vector_sum([(-1,p.VX[0]),(-2,p.VX[1]),
                    (-1,p.VY[0]),(-2,p.VY[1])])
    e=p.vector_sum([(1,p.VX[2]),(1,p.VX[5]),
                    (1,p.VY[2]),(1,p.VY[5])])
    assert family(0,0)==p.wedge(h,e)
    assert not pfaffian(family(0,0))
    assert p.lie_derivative(h,family(0,0))==family(0,0)
    assert not p.lie_derivative(e,family(0,0))
    assert p.rank_certificate(p.parameter_matrix(family(0,0),[]))[0]==15
    # Separate parameter degrees are at most 3: a 4 x 4 grid is unisolvent.
    for u in range(4):
        for v in range(4):
            pi=family(u,v)
            assert (pi.get((0,1),{}),pi.get((2,3),{}))==pure_formula(u,v)
    print('both universal pure-cubic formulas verified by exact interpolation')
    assert p.analyze('conic component at the affine point',family(0,0),
                     derivatives(0,0),expected=17,show=show)[:2]==(67,17)
    point=family(1,2)
    assert p.analyze('conic component at (1,2)',point,
                     derivatives(1,2),expected=17,show=show)==(67,17,80,76)
    co=p.coordinates(point)
    matrix=[co[10+8*i:18+8*i] for i in range(8)]
    assert p.det_mod(matrix)==80
    assert pfaffian(point)
    assert p.rank_certificate(p.parameter_matrix(point,[]))[0]==15
    print('mixed determinant mod101 = 80; pointwise rank 4; orbit rank 15')
    print('affine point rank 2 is smooth on the full Poisson scheme')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
