"""Uniform exact certificate for the independent common-kernel leading pencil.

Place beside check_product.py.  Work over Q(k), but the selected minor is
4*k**8, so the linear classification holds for every nonzero complex k.
The k=0 exclusion and the leading-pencil normalization are proved in the text.
"""
import sympy as s
import check_product as p


def matrix_unit(i,j):
    m=s.zeros(3);m[i,j]=1;return m


def coefficients(m):
    return [m[1,1]-m[0,0],m[2,2]-m[0,0],m[1,0],m[2,0],
            m[1,2],m[2,1],-m[0,1],-m[0,2]]


def field(m):
    return p.vector_sum(zip(coefficients(m),p.VY))


def beta(m,n):
    return s.Matrix(p.coordinates(p.wedge(field(m),field(n)))[74:])


def bracket(m,n):
    return m*n-n*m


def main(show=False):
    E=matrix_unit;I=s.eye(3);k=s.symbols('k',nonzero=True)
    basis=[E(1,1)-I/3,E(2,2)-I/3,E(1,0),E(2,0),E(1,2),E(2,1),-E(0,1),-E(0,2)]
    variables=s.symbols('m0:8 x0:8 y0:8')
    def linear(cs):return sum((v*m for v,m in zip(cs,basis)),s.zeros(3))
    M=linear(variables[:8]);X=linear(variables[8:16]);Y=linear(variables[16:])
    C=E(0,1);D=-E(2,1);K=E(0,0)-E(2,2)
    M0=M-k*K/2;M1=M+k*K/2;M4=k*E(2,0);M5=k*E(0,2)
    quadratic=[bracket(M0,M5)+bracket(C,Y),
        bracket(M0,M1)+bracket(M4,M5)+bracket(X,C)+bracket(D,Y),
        bracket(M4,M1)+bracket(X,D),
        beta(M0,M5)+beta(C,Y),
        beta(M0,M1)+beta(M4,M5)+beta(X,C)+beta(D,Y),
        beta(M4,M1)+beta(X,D)]
    A,b=s.linear_eq_to_matrix([s.expand(c) for q in quadratic for c in list(q)],variables)
    assert A.shape==(57,24)
    u,v,w=s.symbols('u v w')
    MM=s.Matrix([[-k/2,-w/(2*k),0],[0,k,0],[0,u/(2*k),-k/2]])
    XX=s.Matrix([[w/2,0,0],[-k**2,0,0],[-u,-v,-w/2]])
    YY=s.Matrix([[-u/2,-v,-w],[0,0,k**2],[0,0,u/2]])
    solution=s.Matrix(coefficients(MM)+coefficients(XX)+coefficients(YY))
    assert (A*solution-b).applyfunc(s.simplify)==s.zeros(57,1)
    assert solution[[17,22,23],:]==s.Matrix([u,v,w])
    rows=(0,1,2,4,5,7,9,10,11,13,14,16,18,19,25,33,35,36,45,46,56)
    cols=(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,18,19,20,21)
    assert s.factor(A.extract(rows,cols).det())==4*k**8
    print('Quadratic system: rank 21 for every k != 0; exact selected minor = 4*k^8.')
    M0=MM-k*K/2;M1=MM+k*K/2
    lower=[bracket(XX,YY)-2*MM,
        bracket(M0,YY)+bracket(XX,M5)-3*C,
        bracket(M4,YY)+bracket(XX,M1)-3*D,
        beta(M0,YY)+beta(XX,M5),beta(M4,YY)+beta(XX,M1)]
    assert s.expand(lower[0][1,1]-2*k*(k*v-1))==0
    assert s.expand(lower[1][0,0])==k*u
    assert s.expand(lower[2][2,2])==-k*w
    sub={u:0,w:0,v:1/k}
    assert all(s.simplify(c.subs(sub))==0 for q in lower for c in q)
    MM=MM.subs(sub);XX=XX.subs(sub);YY=YY.subs(sub)
    a,b=s.symbols('a b');N=I+a*YY-b*XX
    U=XX+a*(MM-k*K/2)+b*M4+a*a*C+a*b*D
    V=YY+b*(MM+k*K/2)+a*M5+a*b*C+b*b*D
    assert s.expand(N.det())==1
    assert (N.adjugate()*s.diff(N,a)-V).applyfunc(s.simplify)==s.zeros(3)
    assert (N.adjugate()*s.diff(N,b)+U).applyfunc(s.simplify)==s.zeros(3)
    assert beta(XX,YY)==s.Matrix([0]*9+[1/k**2])
    print('Lower equations force u=w=0, k*v=1; N=I+aY-bX is linear with det N=1.')
    print('Exact identity: N^-1 dN = V da - U db; pure B = c^3/k^2.')
    if show:
        print('Rows:',rows);print('Columns:',cols);print('N:',N)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
