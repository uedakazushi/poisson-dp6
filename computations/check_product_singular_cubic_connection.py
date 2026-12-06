"""Universal Weierstrass cubic connections and singular local certificates.

Requires SymPy and the adjacent check_product.py/check_product_net.py.
The universal identities and local certificates support the geometric proof
in papers/sections/product_singular_pure_classification.tex; they do not
replace its exhaustion argument.
"""
import check_product as p
import sympy as s
import check_product_net as net

x0,a,b,c,d=s.symbols('x0 a b c d')
u,v,l=s.symbols('u v l');m=s.symbols('m',nonzero=True)
PARAMETERS=(u,v,l,m)
VARIABLES=(a,b,c,d)
X=s.Matrix([x0,a,b]);Y=s.Matrix([1,c,d])

def poly(expr):
    return {tuple(e):q for e,q in s.Poly(s.expand(expr),*VARIABLES).terms() if q}

def matrix_field(T):
    z=T*Y
    return [s.expand(z[1]-c*z[0]),s.expand(z[2]-d*z[0])]

def point_from_forms(F,B,U,V):
    uu,vv=matrix_field(U),matrix_field(V)
    result={(0,1):poly(F.subs(x0,1)),(0,2):poly(uu[0]),(0,3):poly(uu[1]),
            (1,2):poly(vv[0]),(1,3):poly(vv[1]),(2,3):poly(B)}
    result={k:z for k,z in result.items()if z}
    p.coordinates(result)
    return result

def universal_family():
    k=v+u*l+l*l
    w=m*m-l*l*l-u*l*l-v*l
    F=x0*b*b-a*a*a-u*a*a*x0-v*a*x0*x0-w*x0*x0*x0
    M=s.Matrix([[a-l*x0,0,-b-m*x0],
                [m*x0-b,a+(u+l)*x0,k*x0],
                [0,x0,-a]])
    K=s.Matrix([[a-l*x0,-2*m*x0,-(u+2*l)*a-k*x0],
                [b+m*x0,(u+2*l)*a+k*x0,2*m*a],
                [0,a-l*x0,b-m*x0]])
    assert s.expand(M.det()-F)==0
    assert s.expand(K.det()-2*m*F)==0
    forms=[]
    for z in (x0,a,b):
        numerator=K.adjugate()*(F*s.diff(K,z)-s.diff(M,z)*M.adjugate()*K)
        value=numerator.applyfunc(lambda t:s.cancel(t/(2*m*F)))
        assert s.expand(s.trace(value))==0
        assert all(not (s.denom(t).free_symbols&{x0,a,b})for t in value)
        assert (2*m*F*value-numerator).applyfunc(s.expand)==s.zeros(3)
        forms.append(value)
    assert sum((z*form for z,form in zip(X,forms)),s.zeros(3)).applyfunc(s.expand)==s.zeros(3)
    B=c*c-d+(l+u)*d*d-(2*l+u)*c*c*d-2*m*c*d*d-k*d*d*d
    point=point_from_forms(F,B,-forms[2].subs(x0,1),forms[1].subs(x0,1))
    residual=p.flat(p.jacobi(point))
    assert all(s.cancel(z)==0 for z in residual.values())
    print('Universal determinants, simple-pole Maurer--Cartan formula and Jacobi: PASS.',flush=True)
    return point,F,M,K

def gradient(F):
    g=s.Matrix([s.diff(F,z)for z in X])
    U=(s.eye(3)[:,2]*g.T-X*s.diff(g.T,b)/2).subs(x0,1)
    V=(-s.eye(3)[:,1]*g.T+X*s.diff(g.T,a)/2).subs(x0,1)
    return point_from_forms(F,F.subs({x0:1,a:c,b:d}),U,V)

def substitute(point,evaluation):
    return {key:{e:z.subs(evaluation)for e,z in terms.items()if z.subs(evaluation)!=0}
            for key,terms in point.items()if any(z.subs(evaluation)!=0 for z in terms.values())}

def differentiate(point,z):
    return {key:{e:s.diff(t,z)for e,t in terms.items()if s.diff(t,z)!=0}
            for key,terms in point.items()if any(s.diff(t,z)!=0 for t in terms.values())}

def integer_matrix(matrix):
    denominator=s.ilcm(*[s.denom(z)for row in matrix for z in row])
    return [[int(denominator*z)for z in row]for row in matrix]

def local_certificate(name,point,directions,expected_mixed,show=False):
    assert not p.jacobi(point)
    J=integer_matrix(p.derivative_matrix(point))
    fixed=[row[10:]for row in J]
    D=integer_matrix(p.parameter_matrix(point,directions))
    assert p.annihilates(J,D)
    cj,cf,cd=[p.rank_certificate(z)for z in (J,fixed,D)]
    assert (cj[0],cf[0])==(65,65)
    co=p.coordinates(point)
    cm=p.rank_certificate(integer_matrix([co[10+8*i:18+8*i]for i in range(8)]))
    assert cm[0]==expected_mixed
    assert net.pfaffian(point)
    pure_rank=p.rank_certificate(D[:10])[0]
    assert pure_rank==10
    print(name,': J/fixed-A/D =',cj[0],cf[0],cd[0],
          '; minors mod101 =',cj[3],cf[3],cd[3],
          '; mixed =',cm[0],'; minor =',cm[3],'; pure-A derivative rank =10.',flush=True)
    if cd[0]==19:
        assert cj[0]+cd[0]==84
    else:
        assert cd[0]==18
        assert s.polys.matrices.DomainMatrix.from_Matrix(s.Matrix(J)).rank()==65
        assert s.polys.matrices.DomainMatrix.from_Matrix(s.Matrix(fixed)).rank()==65
    if show:
        for label,cert in [('J',cj),('fixed-A',cf),('D',cd),('mixed',cm)]:
            print(name,label,cert)
    return cj,cf,cd,cm

def normalization_checks(M,K):
    S,T,RHO,EPS=s.symbols('S T RHO EPS')
    nu=s.Matrix([T**3,T*(S*S-EPS*T*T),S*(S*S-EPS*T*T)])
    phi=s.Matrix([T*(S*S-RHO*S*T+(RHO*RHO-EPS)*T*T),
                  (S-RHO*T)*(S*S-EPS*T*T),T*T*(S-RHO*T)])
    parameters={u:EPS,v:0,l:RHO*RHO-EPS,m:RHO*(RHO*RHO-EPS)}
    coordinates=dict(zip(X,nu))
    MM=M.subs(parameters,simultaneous=True).subs(coordinates,simultaneous=True)
    KK=K.subs(parameters,simultaneous=True).subs(coordinates,simultaneous=True)
    NN=(MM.adjugate()*KK).applyfunc(s.expand)
    assert (MM*phi).applyfunc(s.expand)==s.zeros(3,1)
    factor=-2*S*T*T*(S+RHO*T)*(S*S-EPS*T*T)
    assert (NN[:,0]-factor*phi).applyfunc(s.expand)==s.zeros(3,1)
    for i in range(3):
        assert NN[:,i].cross(phi).applyfunc(s.expand)==s.zeros(3,1)
    # The triangular coefficient minor proves that the three sections form
    # a basis.  For basepoint-freeness: at T=0 the middle entry is S^3;
    # otherwise the last entry forces S=RHO*T and the first is (RHO^2-EPS)T^3.
    monomials=(S**3,S*S*T,S*T*T)
    basis=s.Matrix([[s.Poly(z,S,T).coeff_monomial(q)for q in monomials]for z in phi])
    assert s.expand(basis.det())==-1
    assert phi[1].subs(T,0)==S**3
    assert s.expand(phi[0].subs(S,RHO*T)-(RHO*RHO-EPS)*T**3)==0
    nodal=phi.subs({EPS:1,T:1})
    assert ((RHO+1)*nodal.subs(S,1)-(RHO-1)*nodal.subs(S,-1)).applyfunc(s.expand)==s.zeros(3,1)
    cuspidal=phi.subs({EPS:0,T:1})
    assert (RHO*s.diff(cuspidal,S).subs(S,0)+cuspidal.subs(S,0)).applyfunc(s.expand)==s.zeros(3,1)
    Z,C,D,W,CC=s.symbols('Z C D W CC')
    ll=RHO*RHO-EPS;mm=RHO*ll
    BB=C*C*Z-D*Z*Z+(ll+EPS)*D*D*Z-(2*ll+EPS)*C*C*D-2*mm*C*D*D-(ll*ll+EPS*ll)*D**3
    transformed=BB.subs({C:CC-RHO*D,Z:W-RHO*CC+RHO*RHO*D},simultaneous=True)
    assert s.expand(transformed-(CC*CC*(W-RHO*CC)+D*(EPS*CC*CC-W*W)))==0
    print('Normalization image, basis/basepoint conditions, nodal/cuspidal gluing, and pure-B coordinate identity: PASS.',flush=True)

def main(show=False):
    point,F,M,K=universal_family()
    normalization_checks(M,K)
    derivatives=[differentiate(point,z)for z in PARAMETERS]
    values=[('nodal',(1,0,3,6),8),('cuspidal',(0,0,1,1),6)]
    for name,data,mixed in values:
        evaluation=dict(zip(PARAMETERS,data))
        pt=substitute(point,evaluation)
        directions=[pt]+[substitute(q,evaluation)for q in derivatives]
        assert local_certificate(name+' Weierstrass',pt,directions,mixed,show)[2][0]==19
    gradient_parameters=[gradient(x0**(3-i-j)*a**i*b**j)for i,j in p.MONOMS]
    for name,F0,mixed in [('nodal',x0*b*b-a*a*a-x0*a*a,8),
                          ('cuspidal',x0*b*b-a*a*a,6)]:
        local_certificate(name+' gradient',gradient(F0),gradient_parameters,mixed,show)
    print('These certificates prove local smoothness at the displayed points and on open neighborhoods; they do not exhaust all singular gauges.')

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
