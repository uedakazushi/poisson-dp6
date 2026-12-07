"""Full-rank linear horizontal points belong to the cubic component J.

2026-12-07 / v0.29. Python 3 + SymPy. Constructs two polynomial limits of
the existing universal Weierstrass family, identifies their six coefficients
with the normal forms, and certifies 65-dimensional Jacobi rank lower bounds.
Membership in J, its dimension 19, and irreducibility give the upper bound
and the all-parameter conclusion in the accompanying proof.
"""
import argparse
import itertools
import sympy as s
import check_product as engine
import check_product_order_two_pencil_tangent as base
import check_product_singular_cubic_connection as weier

a,b,c,d=base.coords
t=s.symbols('t')


def dictionary(matrix):
    return {ij:{e:q for e,q in s.Poly(matrix[ij],a,b,c,d).terms() if q}
            for ij in itertools.combinations(range(4),2)}


def push(matrix,forward,inverse,scale=1):
    jac=s.Matrix(forward).jacobian(base.coords)
    return (scale*jac*matrix*jac.T).subs(inverse,simultaneous=True).applyfunc(s.cancel)


def normalized_point(kind):
    # The two v0.28 normal forms at (p,h)=(-1,1).
    if kind=='secant':
        f=a*b-1
        U=s.Matrix([[0,-1,0],[-a*a-b,0,1],[a*b-1,-b,0]])
        V=s.Matrix([[0,0,1],[1-a*b,0,a],[a+b*b,-1,0]])
        B=c*d-1
    else:
        f=b-a*a
        U=s.Matrix([[a-1,-1,0],[a*a-a,-a,0],
                    [-2*a*a+a*b-a-b,a-b+1,1]])
        V=s.Matrix([[b,-2,-1],[a*b-a-2*b,1-a,1-a],
                    [-2*a*b+a+b*b+b,-b-1,a-b-1]])
        B=d-c*c
    base.f=f
    return base.bivector(U,V,B)


def main(show=False):
    family,_,_,_=weier.universal_family()
    for kind,epsilon,expected_minor in [('secant',1,15),('tangent',0,60)]:
        parameters={weier.u:epsilon,weier.v:(1-epsilon)*t,
                    weier.l:0,weier.m:t}
        pulled=s.zeros(4)
        for (i,j),terms in family.items():
            coefficient=sum(q*s.prod(z**e for z,e in zip(base.coords,mon))
                            for mon,q in terms.items())
            coefficient=s.cancel(coefficient.subs(parameters,simultaneous=True)
                                 .subs({a:t*a,b:t*b},simultaneous=True)
                                 /t**((i<2)+(j<2)))
            # This is a polynomial family across t=0, not only a finite limit.
            s.Poly(coefficient,t,a,b,c,d,domain=s.QQ)
            pulled[i,j]=coefficient;pulled[j,i]=-coefficient
        assert s.expand(pulled[0,1]-(b*b-t*a**3-epsilon*a*a-(1-epsilon)*a-1))==0
        engine.coordinates(dictionary(pulled))
        base.zero(base.jacobi(pulled))
        limit=pulled.subs(t,0)
        T=(s.Matrix([[-1,0,1],[0,-1,0],[1,0,1]]) if kind=='secant' else
           s.Matrix([[1,0,0],[-1,0,-1],[2,1,2]]))
        yy=s.Matrix([1,c,d]);new=T.inv()*yy;old=T*yy
        first=push(limit,[a,b,new[1]/new[0],new[2]/new[0]],
                   {a:a,b:b,c:old[1]/old[0],d:old[2]/old[0]})
        if kind=='secant':
            normal=push(first,[a+b,b-a,c+d,d-c],
                        {a:(a-b)/2,b:(a+b)/2,c:(c-d)/2,d:(c+d)/2},s.Rational(1,2))
        else:
            normal=push(first,[b,a+1,d,c+1],{a:b-1,b:a,c:d-1,d:c})
        base.zero(normal-normalized_point(kind))
        point=dictionary(normal)
        engine.coordinates(point)
        assert not engine.jacobi(point)
        J=weier.integer_matrix(engine.derivative_matrix(point))
        certificate=engine.rank_certificate(J)
        assert certificate[0]==65 and certificate[3]==expected_minor
        assert engine.det_mod([[J[i][j]for j in certificate[2]]for i in certificate[1]])==expected_minor
        print(kind+': polynomial Weierstrass degeneration, globality, universal Jacobi, '
              'six-coefficient normal-form identity and Jacobi 65-minor: PASS')
        print('Jacobi minor modulo 101:',expected_minor)
        if show:
            print(kind,'Jacobi certificate:',certificate)
    print('PASS: both necessary normal-form families belong to J by the manuscript proof.')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
