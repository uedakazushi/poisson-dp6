"""Integral certificates for two 19-dimensional product-Poisson components.

The polynomial family has degree at most one separately in t, xi, eta.
Its Jacobi expression has degree at most two separately; 27 exact samples
on {0,1,2}^3 therefore certify the universal Jacobi identity over Z.
No external packages or precomputed data are needed.
"""
from itertools import product
from check_product import (BASIS, VY, sum_objects, wedge, casimir_example,
    jacobi, coordinates, analyze, rank_certificate, lie_derivative,
    columns_to_matrix, add, mul)


def from_entries(entries):
    return sum_objects((value,BASIS[index]) for index,value in entries.items())


def family_parts(t):
    casimir,diag=casimir_example()
    standard=sum_objects([(1,wedge(diag[2],diag[6])),
                          (1,wedge(diag[3],diag[7])),
                          (1,wedge(diag[4],diag[5]))])
    cartan=wedge(diag[0],diag[1])
    cremmer=sum_objects([(1,standard),(-1,cartan),
                         (2,wedge(diag[2],diag[4]))])
    base=sum_objects([(t,casimir),(3,cremmer)])
    k1=from_entries({45:6,61:t+3,68:3-t,71:-6,74:t+3})
    k2=from_entries({33:-6,38:-(t+3),40:-6,57:3-t,77:t-3})
    k3=from_entries({11:-6,18:6,52:-(t+3),62:t-3,79:-6})
    return base,k1,k2,k3


def elliptic_family(t,xi,eta):
    return sum_objects(zip([1,xi,eta,xi*eta],family_parts(t)))


def family_derivatives(t,xi,eta):
    _,k1,k2,k3=family_parts(t)
    casimir,_=casimir_example()
    dk1=from_entries({61:1,68:-1,74:1})
    dk2=from_entries({38:-1,57:-1,77:1})
    dk3=from_entries({52:-1,62:1})
    return [sum_objects(zip([1,xi,eta,xi*eta],[casimir,dk1,dk2,dk3])),
            sum_objects([(1,k1),(eta,k3)]),
            sum_objects([(1,k2),(xi,k3)])]


def pure_y_formula(t,xi,eta):
    return from_entries({74:(t+3)*xi,77:(t-3)*eta,
                         79:-6*(1+xi*eta),83:-6})


def main(show=False):
    for t,xi,eta in product(range(3),repeat=3):
        pi=elliptic_family(t,xi,eta)
        assert not jacobi(pi)
        assert not pi.get((0,1),{})
        assert pi.get((2,3),{})==pure_y_formula(t,xi,eta).get((2,3),{})
    print('universal Jacobi identity and pure terms verified by exact interpolation')

    point=elliptic_family(2,1,-1)
    parameters=[point]+family_derivatives(2,1,-1)
    assert analyze('smooth-cubic projection component',point,parameters,
                   expected=19,show=show)==(65,19,82,55)
    mixed=[coordinates(point)[10+8*i:18+8*i] for i in range(8)]
    rm=rank_certificate(mixed)
    assert rm[0]==8 and rm[3]==7
    assert coordinates(point)[74:]==[5,0,0,1,0,0,0,0,0,-6]

    # Pfaffian is nonzero already at a=b=c=d=0; pointwise rank is four.
    pf=add(mul(point[(0,3)],point[(1,2)]),
           mul(point[(0,2)],point[(1,3)]),-1)
    assert pf.get((0,0,0,0))==-25

    # All ten pure-y cubic directions occur in the family/group differential.
    columns=[coordinates(p)[74:] for p in parameters]
    columns += [coordinates(lie_derivative(v,point))[74:] for v in VY]
    projection=columns_to_matrix(columns)
    rc=rank_certificate(projection)
    assert rc[0]==10 and rc[3]==30
    print('mixed rank 8, determinant mod101 = 7; Pfaffian constant coefficient = -25')
    print('pure-y cubic = 5 + d^3 - 6 c^3, a smooth projective Fermat cubic')
    print('pure-cubic projection rank 10, determinant mod101 = 30')
    if show:
        print('  cubic projection minor rows:',rc[1])
        print('  cubic projection minor columns:',rc[2])


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
