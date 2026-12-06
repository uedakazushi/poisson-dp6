"""Two 17-dimensional components with mixed rank four and a triangle pure part.

Standard Python only. Universal polynomial identities, full 84-variable
Jacobi tangent spaces, actual orbit ranks and the smooth boundary are certified.
"""
import check_product as p
from check_product_net import pfaffian
from check_product_borel_secant_components import swap


def parts():
    entries = {0:-1,5:1,10:-1,11:-2,18:-1,19:1,
               29:2,32:1,36:1,79:-1}
    return p.sum_objects((v,p.BASIS[i])for i,v in entries.items()),p.BASIS[39]


def family(t):
    pi,delta=parts()
    return p.sum_objects([(1,pi),(t,delta)])


def main(show=False):
    pi,delta=parts()
    assert not p.jacobi(pi) and not p.jacobi(delta)
    assert not p.jacobi_derivative(pi,delta)
    z=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1]),
                    (1,p.VY[0]),(-1,p.VY[1])])
    assert not p.lie_derivative(z,pi)
    assert p.lie_derivative(z,delta)==p.sum_objects([(3,delta)])
    a,b,c,d=[p.variable(i)for i in range(4)]
    one=p.mon(p.ZERO)
    ac=p.add(a,c,-1);bc=p.add(p.mul(b,c),one,-1)
    # The Pfaffian is quadratic in t, so three exact values certify the identity.
    for t in (0,1,2):
        expected=p.add({e:2*v for e,v in
                        p.mul(bc,p.add(p.mul(ac,d),one,-1)).items()},
                       p.mul(p.mul(c,c),ac),t)
        assert pfaffian(family(t))==expected
        co=p.coordinates(family(t))
        assert co[:10]==[-1,0,0,0,0,1,0,0,0,0]
        assert co[74:]==[0,0,0,0,0,-1,0,0,0,0]
        rows=[co[10+8*i:18+8*i]for i in range(8)]
        assert all(not any(row)for row in rows[4:])
        assert p.rank_certificate(rows)[0]==4
    assert p.analyze('V_x boundary',pi,[pi,delta],17,show)==(67,17,98,8)
    point=family(1)
    assert p.analyze('V_x open orbit',point,[point],17,show)==(67,17,64,24)
    reverse=swap(point)
    assert p.analyze('V_y open orbit',reverse,[reverse],17,show)==(67,17,57,80)
    assert p.rank_certificate(p.parameter_matrix(point,[]))[0]==16
    assert p.rank_certificate(p.parameter_matrix(pi,[pi]))[0]==16
    print('Universal Jacobi, symmetry, Pfaffian and mixed rank four verified.')
    print('V_x,V_y have open G x C* orbits; both full schemes are smooth there.')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
