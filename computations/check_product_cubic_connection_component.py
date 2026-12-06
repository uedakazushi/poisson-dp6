"""Exact point and first-jet certificate for the cubic-connection component.

Requires check_product.py, check_product_net.py, and SymPy.  The universal
Moore construction and its Poisson proof are in the accompanying text.
The two parameter derivatives are computed by exact matrix differentiation
at (u,v)=(2,3), not by finite differences.
"""
import sympy as s
import check_product as p
import check_product_net as net


def moore(t,x):
    t0,t1,t2=t;x0,x1,x2=x
    return s.Matrix([[t0*x0,t1*x2,t2*x1],
                     [t1*x1,t2*x0,t0*x2],
                     [t2*x2,t0*x1,t1*x0]])


def aspoly(z,variables):
    return {tuple(e):q for e,q in s.Poly(s.expand(z),*variables).terms() if q}


def integer_matrix(matrix):
    denominator=s.ilcm(*[s.denom(c) for row in matrix for c in row])
    return [[int(denominator*c) for c in row] for row in matrix]


def point_and_derivatives():
    x0,a,b,c,d,u,v=s.symbols('x0 a b c d u v')
    variables=(a,b,c,d);x=s.Matrix([x0,a,b]);I=s.eye(3)
    M=moore((1,u,v),x)
    q=(v**3-u**3,u*(1-v**3),v*(u**3-1))
    N=moore(q,x)
    evaluation={u:2,v:3}
    def jets(z):
        return [z.subs(evaluation),s.diff(z,u).subs(evaluation),s.diff(z,v).subs(evaluation)]
    mj=jets(M);nj=jets(N)
    md=jets(M.det());nd=jets(N.det())
    ma=jets(M.adjugate());na=jets(N.adjugate())
    denominator=jets(u*v*N.det())
    fj=jets(s.cancel(M.det()/(u*v)))
    omega=[[],[],[]]
    for z in (a,b):
        B=s.diff(nj[0],z)*md[0]-s.diff(mj[0],z)*ma[0]*nj[0]
        numerator=na[0]*B
        value=numerator.applyfunc(lambda w:s.cancel(w/denominator[0]))
        values=[value]
        for j in (1,2):
            derivativeB=(s.diff(nj[j],z)*md[0]+s.diff(nj[0],z)*md[j]
                -s.diff(mj[j],z)*ma[0]*nj[0]-s.diff(mj[0],z)*ma[j]*nj[0]
                -s.diff(mj[0],z)*ma[0]*nj[j])
            derivativeN=na[j]*B+na[0]*derivativeB
            derivative=(derivativeN-value*denominator[j]).applyfunc(
                lambda w:s.cancel(w/denominator[0]))
            values.append(derivative)
        for j,value in enumerate(values):
            value=(value-s.trace(value)*I/3).applyfunc(s.cancel)
            assert all(s.denom(entry).is_number for entry in value)
            omega[j].append(value.subs(x0,1))
    result=[]
    y=s.Matrix([1,c,d])
    for cubic,forms in zip(fj,omega):
        V,U=forms[0],-forms[1]
        def field(T):
            w=T*y
            return (s.expand(w[1]-c*w[0]),s.expand(w[2]-d*w[0]))
        uu,vv=field(U),field(V)
        R={(0,2):aspoly(uu[0],variables),(0,3):aspoly(uu[1],variables),
           (1,2):aspoly(vv[0],variables),(1,3):aspoly(vv[1],variables)}
        f=s.expand(cubic.subs(x0,1))
        pure={(0,1):aspoly(f,variables),
              (2,3):aspoly(f.subs({a:c,b:d}),variables)}
        point=p.sum_objects([(1,R),(1,pure)])
        p.coordinates(point)
        result.append(point)
    return result


def main(show=False):
    point,du,dv=point_and_derivatives()
    assert not p.jacobi(point)
    assert not p.jacobi_derivative(point,du)
    assert not p.jacobi_derivative(point,dv)
    J=integer_matrix(p.derivative_matrix(point))
    D=integer_matrix(p.parameter_matrix(point,[point,du,dv]))
    assert p.annihilates(J,D)
    rj=p.rank_certificate(J);rd=p.rank_certificate(D)
    print('Full Jacobi rank / family differential rank:',rj[0],rd[0],flush=True)
    print('Minor residues mod101:',rj[3],rd[3],flush=True)
    assert (rj[0],rd[0])==(65,19)
    co=p.coordinates(point)
    rm=p.rank_certificate(integer_matrix([co[10+8*i:18+8*i] for i in range(8)]))
    assert rm[0]==8
    assert co[:10]==co[74:]==[1,0,0,1,0,-6,0,0,0,1]
    pf=net.pfaffian(point).get(p.ZERO,0)
    assert pf==s.Rational(361,91)
    print('Mixed rank 8; minor residue:',rm[3],flush=True)
    print('Both pure cubics = 1+a^3+b^3-6ab; Pfaffian at origin = 361/91.',flush=True)
    if show:
        for name,certificate in [('Jacobi',rj),('family differential',rd),('mixed tensor',rm)]:
            print(name,certificate)
        print('Point 84 coefficients:',co)
        print('u derivative:',p.coordinates(du));print('v derivative:',p.coordinates(dv))


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
