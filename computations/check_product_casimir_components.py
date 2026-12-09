"""Exact certificates for the two Casimir standard-r components.

2026-12-10 / v0.57. Uses the existing sparse polynomial and factor-exchange
helpers. All coefficient
identities are over Z; nonzero minors modulo 101 provide rank lower bounds.
"""
from itertools import combinations
from check_product import (BASIS, VX, VY, add, mul, wedge, sum_objects,
    jacobi, jacobi_derivative, casimir_example, coordinates, analyze,
    rank_certificate, derivative_matrix, parameter_matrix, mon, ZERO, variable,
    vector_sum, det_mod, lie_derivative)
from check_product_triangle_ranktwo import swap_factors


def standard_dual_family():
    casimir, diag = casimir_example()
    standard = sum_objects([(1, wedge(diag[2], diag[6])),
                           (1, wedge(diag[3], diag[7])),
                           (1, wedge(diag[4], diag[5]))])
    cartan = wedge(diag[0], diag[1])
    return [casimir, standard, cartan]


def standard_same_family():
    a,b,c,d=[variable(i) for i in range(4)]
    left={0:add(c,a,-1),1:add(d,b,-1)}
    right={2:add(a,c,-1),3:add(b,d,-1)}
    casimir=wedge(left,right)
    # The individual fields left/right are only local; their wedge is global.
    coordinates(casimir)
    diag=[vector_sum([(1,x),(1,y)]) for x,y in zip(VX,VY)]
    assert all(not lie_derivative(v,casimir) for v in diag)
    standard=sum_objects([(1,wedge(diag[2],diag[6])),
                          (1,wedge(diag[3],diag[7])),
                          (1,wedge(diag[4],diag[5]))])
    cartan=wedge(diag[0],diag[1])
    return [casimir,standard,cartan]


def pfaffian(point):
    return add(add(mul(point.get((0, 1), {}), point.get((2, 3), {})),
                   mul(point.get((0, 2), {}), point.get((1, 3), {})), -1),
               mul(point.get((0, 3), {}), point.get((1, 2), {})))


def expected_pfaffian(t, u):
    one=mon(ZERO)
    a,b,c,d=[variable(i) for i in range(4)]
    ac,bd=mul(a,c),mul(b,d)
    q0=add(add(one,ac),bd)
    q1=add(add(mon(ZERO,t+u),ac,t-u),bd,t-u)
    q2=add(add(mon(ZERO,t+u),ac,t+u),bd,t-u)
    return {e:-co for e,co in mul(q0,mul(q1,q2)).items()}


def expected_same_pfaffian(t,u,v):
    a,b,c,d=[variable(i) for i in range(4)]
    q1=add(a,c,-1)
    q2=add(mul(a,d),mul(b,c),-1)
    q3=add({e:(t+u)*co for e,co in b.items()},d,u-t)
    return {e:(u-v)*co for e,co in mul(q1,mul(q2,q3)).items() if (u-v)*co}


def factor_exchange():
    for family, signs in ((standard_dual_family(), (-1, -1, 1)),
                          (standard_same_family(), (-1, 1, 1))):
        for point, sign in zip(family, signs):
            assert swap_factors(point) == sum_objects([(sign, point)])
    print('Both Casimir linear families and their component closures are exchange-invariant')


def main(show=False):
    factor_exchange()
    family=standard_dual_family()
    assert all(not jacobi(p) for p in family)
    assert all(not jacobi_derivative(family[i],family[j])
               for i,j in combinations(range(3),2))
    point=sum_objects(zip([1,2,3],family))
    assert analyze('dual-Casimir standard component',point,family,
                   expected=17,show=show)==(67,17,21,23)
    mixed=[coordinates(point)[10+8*i:18+8*i] for i in range(8)]
    assert rank_certificate(mixed)[0]==8
    assert rank_certificate(mixed)[3]==80

    # Pfaffian is quadratic in (t,u,v); equality at a unisolvent integral grid
    # proves the general polynomial identity without a symbolic dependency.
    for t in range(4):
        for u in range(4):
            for v in range(3):
                p=sum_objects(zip([t,u,v],family))
                assert pfaffian(p)==expected_pfaffian(t,u)
    assert pfaffian(point)
    print('mixed rank 8, determinant mod101 = 80; pointwise rank 4')
    print('universal Pfaffian product identity verified on a unisolvent grid')

    same=standard_same_family()
    assert all(not jacobi(p) for p in same)
    assert all(not jacobi_derivative(same[i],same[j])
               for i,j in combinations(range(3),2))
    point=sum_objects(zip([1,2,3],same))
    assert analyze('same-Casimir standard component',point,same,
                   expected=17,show=show)==(67,17,13,88)
    entries=coordinates(point)
    matrix=[entries[10+8*i:18+8*i] for i in range(8)]
    assert det_mod(matrix)==21
    for t in range(4):
        for u in range(4):
            for v in range(3):
                p=sum_objects(zip([t,u,v],same))
                assert pfaffian(p)==expected_same_pfaffian(t,u,v)
    assert pfaffian(point)
    assert not pfaffian(same[0])
    c=coordinates(same[0]); matrix=[c[10+8*i:18+8*i] for i in range(8)]
    assert det_mod(matrix)==98
    print('same component: mixed rank 8, determinant mod101 = 21')
    print('same Casimir: pointwise rank 2, mixed determinant mod101 = 98')
    print('both universal Pfaffian identities and all compatibility identities passed')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
