"""Integral certificates for two 19-dimensional product-Poisson components.

The polynomial family has degree at most one separately in t, xi, eta.
Its Jacobi expression has degree at most two separately; 27 exact samples
on {0,1,2}^3 therefore certify the universal Jacobi identity over Z.
No external packages or precomputed data are needed.
"""
from itertools import product
from check_product import (BASIS, MONOMS, VY, sum_objects, wedge, casimir_example,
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


def check_elliptic_invariants():
    """Trace-pairing invariants, proved by exact polynomial interpolation."""
    gram3={(0,0):2,(0,1):-1,(1,0):-1,(1,1):2,
           (2,6):-3,(6,2):-3,(3,7):-3,(7,3):-3,
           (4,5):3,(5,4):3}
    # Integer matrices 3 M_i in the fixed projective-vector-field basis.
    matrices=[]
    for i,j,sign in [(1,1,1),(2,2,1),(1,0,1),(2,0,1),
                     (1,2,1),(2,1,1),(0,1,-1),(0,2,-1)]:
        a=[[0]*3 for _ in range(3)]
        a[i][j]=3*sign
        if i==j:
            for k in range(3): a[k][k]-=sign
        matrices.append(a)
    def trace3(a,b,c):
        return sum(a[i][j]*b[j][k]*c[k][i]
                   for i,j,k in product(range(3),repeat=3))
    tensor54={}
    for i,j,k in product(range(8),repeat=3):
        a,b,c=matrices[i],matrices[j],matrices[k]
        value=trace3(a,b,c)+trace3(a,c,b)
        if value: tensor54[i,j,k]=value
    assert len(tensor54)==56
    for t,xi,eta in product(range(4),repeat=3):
        q=xi*eta
        co=coordinates(elliptic_family(t,xi,eta))
        r=[co[10+8*i:18+8*i] for i in range(8)]
        i2=sum(v*w*r[i][j]*r[k][ell]
               for (i,k),v in gram3.items()
               for (j,ell),w in gram3.items())
        i3=sum(v*w*r[i][a]*r[j][b]*r[k][c]
               for (i,j,k),v in tensor54.items()
               for (a,b,c),w in tensor54.items())
        assert i2==72*(t*t+3*q*q-30*q-6)
        assert i3==-19440*t*(6*q-t-3)*(6*q+t-3)
    print('quadratic/cubic trace invariant identities verified universally')
    check_fourth_and_determinant(gram3)
    # Clear (m-L)^3 in the invariant Weierstrass equation. The separate
    # degree bounds in (m,L,k) are (9,9,3), so this grid proves the identity.
    for m,L,k in product(range(10),range(10),range(4)):
        u=m-L
        xnum=(36*L*L-36*m*L+3*m*m)*u+k
        z2num=9*L*L*u+k
        hnum=(-72*L*L+108*m*L-36*m*m)*u+k
        aa=162*k*m-27*m**4
        bb=-243*k*k+810*k*m**3+54*m**6
        assert z2num*hnum*hnum==xnum**3+aa*xnum*u*u+bb*u**3
    for m,k in product(range(13),range(5)):
        aa=162*k*m-27*m**4
        bb=-243*k*k+810*k*m**3+54*m**6
        assert -4*aa**3-27*bb**2==-59049*k*(3*k+4*m**3)**3
    print('invariant Weierstrass equation and discriminant verified universally')


def check_fourth_and_determinant(gram3):
    """Certify I4=8(X^2-A) and det(R)=3X^4+6AX^2+12BX-A^2 over Z."""
    # diag(s,1,s^-1) on x and its dual on y give these basis weights.
    # The four family terms have weights 0,3,-3,0, for every t: their
    # coefficients are linear in t, so two exact values certify this.
    wx=[0,0,-1,-2,1,-1,1,2]
    weights=[i+2*j-3 for i,j in MONOMS]
    weights += [a-b for a in wx for b in wx]
    weights += [3-i-2*j for i,j in MONOMS]
    for t in (0,1):
        for field,weight in zip(family_parts(t),(0,3,-3,0)):
            assert all(not c or w==weight
                       for c,w in zip(coordinates(field),weights))
    # Thus invariant polynomials depend on xi,eta only through q=xi*eta;
    # proving the identity at xi=1 proves it on a dense set, hence everywhere.
    # Scaling lambda is restored by homogeneity (degrees 4 and 8).
    def determinant(matrix):
        a=[row[:] for row in matrix]
        sign,previous=1,1
        for i in range(len(a)-1):
            pivot=next((j for j in range(i,len(a)) if a[j][i]),None)
            if pivot is None: return 0
            if pivot!=i:
                a[i],a[pivot]=a[pivot],a[i]
                sign=-sign
            value=a[i][i]
            for j in range(i+1,len(a)):
                entry=a[j][i]
                for k in range(i+1,len(a)):
                    a[j][k],remainder=divmod(value*a[j][k]-entry*a[i][k],previous)
                    assert not remainder
                a[j][i]=0
            previous=value
        return sign*a[-1][-1]
    # R(t,1,q) is bilinear. Both sides of the I4 and determinant identities
    # have separate degree bounds (4,4) and (8,8), respectively. The exact
    # 5x5 and 9x9 integer grids are therefore universal certificates.
    for t,q in product(range(9),repeat=2):
        co=coordinates(elliptic_family(t,1,q))
        r=[co[10+8*i:18+8*i] for i in range(8)]
        m,k=1+q,(t*t-9)*q
        x=t*t+3*q*q-30*q-6
        aa=162*k*m-27*m**4
        bb=-243*k*k+810*k*m**3+54*m**6
        assert determinant(r)==3*x**4+6*aa*x*x+12*bb*x-aa*aa
        if t<5 and q<5:
            b=[[sum(value*r[i][a]*r[j][c] for (a,c),value in gram3.items())
                for j in range(8)] for i in range(8)]
            s=[[sum(b[i][a]*gram3.get((a,j),0) for a in range(8))
                for j in range(8)] for i in range(8)]
            # s = R(3K)R^t(3K), so tr(s^2)=81 I4.
            assert sum(s[i][j]*s[j][i] for i,j in product(range(8),repeat=2))==648*(x*x-aa)
    print('I4 and mixed determinant / 3-division polynomial identities verified universally')


def main(show=False):
    for t,xi,eta in product(range(3),repeat=3):
        pi=elliptic_family(t,xi,eta)
        assert not jacobi(pi)
        assert not pi.get((0,1),{})
        assert pi.get((2,3),{})==pure_y_formula(t,xi,eta).get((2,3),{})
    print('universal Jacobi identity and pure terms verified by exact interpolation')
    check_elliptic_invariants()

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
