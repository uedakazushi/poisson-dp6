"""Exact certificates for the degree-three relative Poisson quotient.

Run: python computations/check_product_relative_quotient.py. Requires SymPy and the existing
check_product{,_elliptic}.py. All identities are checked over rational
function fields, not by numeric sampling.
"""
import sympy as S
from check_product import coordinates
from check_product_elliptic import elliptic_family


def matrix_zero(a):
    return all(S.cancel(x) == 0 for x in a)


def main():
    lam,z,m,beta = S.symbols('lam z m beta')
    t=z/lam
    q=(m-lam)/lam
    xi=-6/(beta*(t+3))
    eta=q/xi
    scale=-beta/(6*lam)
    co=coordinates(elliptic_family(t,xi,eta))
    right=S.diag(1,1,1,scale,1/scale,scale,1,1/scale)
    mixed=lam*S.Matrix(8,8,co[10:74])*right
    basis=[]
    for i,j,sign in [(1,1,1),(2,2,1),(1,0,1),(2,0,1),
                     (1,2,1),(2,1,1),(0,1,-1),(0,2,-1)]:
        a=S.zeros(3); a[i,j]=sign
        if i==j:a-=sign*S.eye(3)/3
        basis.append(a)
    H=S.diag(1,1,6/(t+3))
    actual=[H*sum((mixed[i,j]*basis[i] for i in range(8)),S.zeros(3))*H.inv()
            for j in range(8)]
    r=m-lam; p=z-3*lam; h=z+3*lam; u=2*m-3*lam
    G=S.Matrix([[0,-1,0],[0,0,1],[-beta,0,0]])
    L=S.Matrix([[0,0,-p/beta],[h,0,0],[0,-6*r,0]])
    expected=[-L*G-2*m*S.eye(3), G*L+2*m*S.eye(3),
              L,G,L**2,-G**2,L*G**2,G*L**2]
    assert matrix_zero(L**3-6*r*p*h/beta*S.eye(3))
    assert all(matrix_zero(a-b) for a,b in zip(actual,expected))
    print('Eight normalized mixed matrices derived from the original Poisson family exactly')
    Y0,Y1,Y2=S.symbols('Y0 Y1 Y2')
    determinant=(Y0*S.eye(3)+Y1*G-Y2*L).det()
    cubic=Y0**3+beta*Y1**3-6*r*p*h/beta*Y2**3-6*m*Y0*Y1*Y2
    assert S.cancel(determinant-cubic)==0
    print('Linear determinantal representation of the fixed Hesse cubic verified exactly')

    lp=m-lam/2+z/6
    zp=3*m-9*lam/2-z/2
    transform={lam:lp,z:zp}
    def tau(f):return f.subs(transform,simultaneous=True)
    assert S.expand(tau(tau(lp))-lam)==0
    assert S.expand(tau(tau(zp))-z)==0
    assert S.expand(tau(r)+p/6)==0
    assert S.expand(tau(p)+h)==0
    assert S.expand(tau(h)-6*r)==0
    assert S.expand(tau(r*p*h)-r*p*h)==0
    assert matrix_zero(G**3-beta*S.eye(3))
    assert all(matrix_zero(tau(a)*G-G*a) for a in expected)
    print('Order-three deck action preserves k and is simultaneous PGL3 conjugation')
    X=3*u*u+z*z-9*m*m
    Y=z*(z*z-9*u*u)
    assert S.expand(tau(X)-X)==0
    assert S.expand(tau(Y)-Y)==0
    kk=r*p*h
    aa=162*kk*m-27*m**4
    bb=-243*kk**2+810*kk*m**3+54*m**6
    assert S.expand(Y*Y-X**3-aa*X-bb)==0
    print('Both trace invariants and the elliptic cubic are preserved exactly')
    # The only affine fixed point is lam=2m/3,z=0, forcing 3k+4m^3=0.
    assert S.solve([lp-lam,zp-z],[lam,z])=={lam:2*m/3,z:0}
    assert S.cancel(3*kk.subs({lam:2*m/3,z:0})+4*m**3)==0
    print('No affine fixed point occurs under the smoothness hypothesis')


def check_zero_cubic_isomorphism():
    x,y,z,b,c,m=S.symbols('x y z b c m')
    alpha=b*c
    k=-alpha**3/S.Integer(6)
    disc=4*m**3+3*k
    T=2*m*x+alpha*b*y+alpha*c*z
    X=6*disc*x-9*m*m*T
    Y=9*alpha*disc*(b*y-c*z)
    aa=162*k*m-27*m**4
    bb=-243*k*k+810*k*m**3+54*m**6
    F=x**3+b**3*y**3+c**3*z**3-6*m*x*y*z
    M=S.Matrix([[S.diff(v,u) for u in (x,y,z)] for v in (X,Y,T)])
    determinant=-648*k*disc**2
    assert S.expand(M.det()-determinant)==0
    assert S.expand(Y*Y*T-X**3-aa*X*T*T-bb*T**3-determinant*F)==0
    print('Zero cubic and invariant elliptic cubic are projectively Poisson-isomorphic exactly')


if __name__=='__main__':
    main()
    check_zero_cubic_isomorphism()
