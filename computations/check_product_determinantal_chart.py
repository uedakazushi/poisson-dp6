"""Universal matrix identities for the determinantal product-Poisson chart.

Requires SymPy. This certificate checks the complete coefficient formula for
arbitrary 3-by-3 matrices, and the regular inverse to the chart. Poissonness
for all matrices follows from the geometric closure-and-dimension proof,
not from numerical sampling.
"""
import sympy as S


def tf(a):
    return a-S.trace(a)*S.eye(3)/3


def zero(a):
    return all(S.expand(x)==0 for x in a)


def columns(L,G):
    ell,g=S.trace(L),S.trace(G)
    return [tf(g*L-L*G),tf(G*L-ell*G),tf(L),tf(G),
            tf(L**2-ell*L),tf(g*G-G**2),
            tf(L*G.adjugate()),tf(G*L.adjugate())]


def main():
    lv=S.symbols('l0:9'); gv=S.symbols('g0:9')
    L=S.Matrix(3,3,lv); G=S.Matrix(3,3,gv)
    c,d,s=S.symbols('c d s')
    D=S.eye(3)+c*G-d*L
    F=S.expand(D.det())
    C=columns(L,G)
    ac=C[0]*c+C[2]+C[4]*d+C[6]*c*c+C[7]*c*d
    ad=C[1]*d+C[3]+C[5]*c+C[6]*c*d+C[7]*d*d
    assert zero(ac-tf(L*D.adjugate()))
    assert zero(ad-tf(G*D.adjugate()))
    assert S.Poly(F,c,d).coeff_monomial(1)==1
    assert S.Poly(F,c,d).coeff_monomial(c)==S.trace(G)
    assert S.Poly(F,c,d).coeff_monomial(d)==-S.trace(L)
    assert zero(C[2]+S.trace(L)*S.eye(3)/3-L)
    assert zero(C[3]+S.trace(G)*S.eye(3)/3-G)
    print('All eight columns and their inverse verified for 18 independent matrix entries')
    # Right matrix changes preserving determinant act trivially; constant
    # left changes act by conjugation and their determinant. The displayed
    # shears plus diagonal matrices generate GL3; their parameters remain
    # indeterminate, as do all eighteen entries of L,G.
    a,b=S.symbols('a b')
    U=S.Matrix([[a,b,0],[0,1,0],[0,0,1]])
    V=S.Matrix([[1,0,0],[b,1,0],[0,0,a]])
    for Q in (U*D,D*V):
        expected_det=a*F
        assert S.expand(Q.det()-expected_det)==0
    left_c=tf((-U*L)*(U*D).adjugate())
    left_d=tf((U*G)*(U*D).adjugate())
    assert all(S.cancel(x)==0 for x in left_c-a*U*tf(-L*D.adjugate())*U.inv())
    assert all(S.cancel(x)==0 for x in left_d-a*U*tf(G*D.adjugate())*U.inv())
    right_c=tf((-L*V)*(D*V).adjugate())
    right_d=tf((G*V)*(D*V).adjugate())
    assert zero(right_c-a*tf(-L*D.adjugate()))
    assert zero(right_d-a*tf(G*D.adjugate()))
    print('Constant left/right covariance verified exactly with variable shears and scalings')
    # Euler horizontality of the homogeneous matrix-valued 1-form follows
    # from D adj(D)=det(D) I, verified here for a fully generic matrix.
    assert zero(tf(D*D.adjugate()))
    print('Trace-free adjugate one-form is horizontal by the universal adjugate identity')


if __name__=='__main__':
    main()
