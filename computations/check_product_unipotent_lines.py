"""Exact checks for the squarefree concurrent-lines unipotent reduction.

Standalone SymPy checks and optional full Jacobi/jet certificates. Requires SymPy.
Includes the two W branches and their tacnode at the unipotent tangent point.
2026-12-06 / v0.23.
"""
import itertools
import sys
import sympy as s

a,b,c,d,u,kappa,Acoef=s.symbols('a b c d u kappa Acoef')
f=b-a*a
J=s.zeros(4)
J[0,1]=f
J[0,2]=u*c*c
J[0,3]=d+u*c*d
J[1,2]=2*a*u*c*c+kappa*c*d
J[1,3]=2*a*d+2*a*u*c*d+kappa*d*d
J[2,3]=Acoef*c*c*d
for i,j in itertools.combinations(range(4),2):J[j,i]=-J[i,j]
vars=[a,b,c,d]
for i,j,k in itertools.combinations(range(4),3):
    jac=s.expand(sum(J[i,l]*s.diff(J[j,k],vars[l])+J[j,l]*s.diff(J[k,i],vars[l])+J[k,l]*s.diff(J[i,j],vars[l]) for l in range(4)))
    assert jac==0,(i,j,k,s.factor(jac))
pf=s.factor(J[0,1]*J[2,3]-J[0,2]*J[1,3]+J[0,3]*J[1,2])
assert s.expand(pf-c*d*(Acoef*f*c+kappa*d))==0
print('Universal Jacobi=0; Pfaffian=c*d*(Acoef*(b-a^2)*c+kappa*d).')

# Every u*kappa*Acoef != 0 point is in the same G x C* orbit.
rescale=Acoef/u
weights=[rescale,rescale**2,u,rescale*kappa]
source_subs={v:v/w for v,w in zip(vars,weights)}
for i,j in itertools.combinations(range(4),2):
    transformed=weights[i]*weights[j]/rescale*J[i,j].subs(source_subs,simultaneous=True)
    normalized=J[i,j].subs({u:1,kappa:1,Acoef:1},simultaneous=True)
    assert s.factor(transformed-normalized)==0
print('All nonzero-parameter unipotent tangent points share one G x C* orbit.')


# Rational gauge to M dlog f, proving the advertised projective monodromy.
D=s.diag(s.Rational(1,3),s.Rational(1,3),-s.Rational(2,3))
N=s.zeros(3);N[0,1]=1
K=s.zeros(3);K[0,2]=1
M=D+u*N
G=s.eye(3)-kappa*a/f*K
assert G.det()==1
for v in (a,b):
    omega=G.inv()*G.diff(v)+G.inv()*M*G*s.diff(f,v)/f
    expected=M*s.diff(f,v)/f-(kappa/f*K if v==a else s.zeros(3))
    assert (omega-expected).applyfunc(s.factor)==s.zeros(3)
assert D*N-N*D==s.zeros(3)
assert M*K-K*M==K
print('Rational gauge checked; monodromy is scalar*(I-2*pi*i*u*E01).')

# Full quadratic g equation for the two constant horizontal factors branch.
g00,g10,g01,g20,g11,g02,k=s.symbols('g00 g10 g01 g20 g11 g02 k')
g=g00+g10*a+g01*b+g20*a*a+g11*a*b+g02*b*b
gvars=(g00,g10,g01,g20,g11,g02,k)
for name,ff in [('secant',a*b-1),('tangent',b-a*a)]:
    bracket=s.diff(ff,a)*s.diff(g,b)-s.diff(ff,b)*s.diff(g,a)
    eq=s.Poly(s.expand(kappa-bracket-k*ff),a,b)
    sol=s.linsolve(eq.coeffs(),gvars)
    if name=='secant':
        assert sol==s.EmptySet
    else:
        assert sol==s.FiniteSet((g00,-kappa,-g20,g20,0,0,0))
    print(name,'quadratic g solutions:',sol)

# global homogeneous-form condition kills every cubic part of g.
h30,h21,h12,h03=s.symbols('h30 h21 h12 h03')
gg=h30*a**3+h21*a*a*b+h12*a*b*b+h03*b**3
# theta=dg/f corresponds to U=-g_b,V=g_a. A global projective vector field
# has U_2=a*(la*a+lb*b), V_2=b*(la*a+lb*b).
la,lb=s.symbols('la lb')
eqs=s.Poly(-s.diff(gg,b)-a*(la*a+lb*b),a,b).coeffs()+s.Poly(s.diff(gg,a)-b*(la*a+lb*b),a,b).coeffs()
assert s.linsolve(eqs,(h30,h21,h12,h03,la,lb))==s.FiniteSet((0,0,0,0,0,0))
print('Global projective-field condition forces deg(g)<=2.')

def check_remaining_012():
    """Complete fixed-normal-form check, after the geometric orbit reduction.

    The two nonzero coefficients lam,mu are kept independent; setting them to
    one would incorrectly exclude the unique trivial-monodromy solution.
    """
    source=[(a,0),(0,b),(1,0),(0,1),(b,0),(0,a),(a*a,a*b),(a*b,b*b)]
    target=[(c,0),(0,d),(1,0),(0,1),(d,0),(0,c)]
    cs=s.symbols('m:48');lam,mu=s.symbols('lam mu')
    uu=s.Matrix([sum(cs[6*i+j]*source[i][0]*target[j][k]for i in range(8)for j in range(6))for k in range(2)])
    vv=s.Matrix([sum(cs[6*i+j]*source[i][1]*target[j][k]for i in range(8)for j in range(6))for k in range(2)])
    cases=[
        ('secant, q=CcapL, rank3',a*b-1,a+c+b*d,'empty'),
        ('secant, q=CcapL, rank2',a*b-1,c+b*d,'empty'),
        ('secant, q=LminusC, rank3',a*b-1,a+b+c+(a-b)*d,'linear-empty'),
        ('secant, q=LminusC, rank2',a*b-1,c+(a-b)*d,'linear-empty'),
        ('secant, q=CminusL, rank3',a*b-1,1+(a-1)*c+(b-1)*d,'linear-empty'),
        ('secant, q=CminusL, rank2',a*b-1,(a-1)*c+(b-1)*d,'empty'),
        ('secant, dependent a',a*b-1,a+c,'linear-empty'),
        ('secant, dependent a+b',a*b-1,a+b+c,'linear-empty'),
        ('tangent, q=CcapL, rank3',b-a*a,b+c+a*d,'trivial'),
        ('tangent, q=CcapL, rank2',b-a*a,c+a*d,'mu-zero'),
        ('tangent, q=LminusC, rank3',b-a*a,a+c+b*d,'linear-empty'),
        ('tangent, q=LminusC, rank2',b-a*a,c+b*d,'linear-empty'),
        ('tangent, q=CminusL, rank3',b-a*a,1+a*c+b*d,'linear-empty'),
        ('tangent, q=CminusL, rank2',b-a*a,a*c+b*d,'empty'),
        ('tangent, dependent a',b-a*a,a+c,'linear-empty'),
        ('tangent, dependent b',b-a*a,b+c,'linear-empty')]
    for name,ff,vlin,expected in cases:
        row=s.Matrix([s.diff(vlin,c),s.diff(vlin,d)])
        eq=[row.dot(uu)-s.diff(ff,b)*vlin+ff*s.diff(vlin,b),
            row.dot(vv)-ff*s.diff(vlin,a)+s.diff(ff,a)*vlin,
            s.diff(uu[0],c)+s.diff(uu[1],d)-s.diff(ff,b),
            s.diff(vv[0],c)+s.diff(vv[1],d)+s.diff(ff,a)]
        eqs=[coef for e in eq for coef in s.Poly(e,*vars).coeffs()]
        ls=s.linsolve(eqs,cs)
        if expected=='linear-empty':
            assert ls==s.EmptySet,name
            print('012:',name,'-- linear obstruction');continue
        assert ls!=s.EmptySet,name
        dic=dict(zip(cs,next(iter(ls))));U=uu.subs(dic);V=vv.subs(dic)
        pars=sorted(set().union(*(e.free_symbols for e in list(U)+list(V)))-set(vars),key=str)
        assert len(pars)==3,(name,pars)
        numerator=s.expand(lam*vlin*vlin+mu*ff*vlin+U[0]*V[1]-U[1]*V[0])
        residual=[coef for w in (a,b) for coef in s.Poly(s.expand(ff*s.diff(numerator,w)-numerator*s.diff(ff,w)),*vars).coeffs()]
        JJ=s.zeros(4);JJ[0,1]=ff;JJ[0,2]=U[0];JJ[0,3]=U[1];JJ[1,2]=V[0];JJ[1,3]=V[1]
        for i,j in itertools.combinations(range(4),2):JJ[j,i]=-JJ[i,j]
        for i,j,k in [(0,1,2),(0,1,3)]:
            jac=s.expand(sum(JJ[i,l]*s.diff(JJ[j,k],vars[l])+JJ[j,l]*s.diff(JJ[k,i],vars[l])+JJ[k,l]*s.diff(JJ[i,j],vars[l])for l in range(4)))
            residual+=s.Poly(jac,*vars).coeffs()
        unknowns=pars+[lam,mu]
        assert all(s.Poly(e,*unknowns).total_degree()<=1 for e in residual),name
        ans=s.linsolve(residual,unknowns)
        if expected=='empty':assert ans==s.EmptySet,name
        else:
            assert ans!=s.EmptySet,name
            vals=next(iter(ans));sub=dict(zip(unknowns,vals))
            assert vals[-2]==-1,name
            if expected=='mu-zero':assert vals[-1]==0,name
            else:
                assert vals[-1]==1,name
                assert s.expand(numerator.subs(sub))==0,name
                Us=U.subs(sub).applyfunc(s.expand);Vs=V.subs(sub).applyfunc(s.expand)
                assert Us==s.Matrix([a*a+c+a*d,0])
                assert Vs==s.Matrix([a*b+a*c+b*d,b+c+a*d])
                JJ0=JJ.subs(sub)
                for i,j,k in itertools.combinations(range(4),3):
                    assert s.expand(sum(JJ0[i,l]*s.diff(JJ0[j,k],vars[l])+JJ0[j,l]*s.diff(JJ0[k,i],vars[l])+JJ0[k,l]*s.diff(JJ0[i,j],vars[l])for l in range(4)))==0
                q=(b+c+a*d)/ff;h=d+a*q
                for first in (q,h):
                    assert s.factor(s.diff(first,a)-sum(Vs[j]*s.diff(first,vars[j+2]) for j in range(2))/ff)==0
                    assert s.factor(s.diff(first,b)+sum(Us[j]*s.diff(first,vars[j+2]) for j in range(2))/ff)==0
                NN=s.Matrix([[ff,0,0],[b,1,a],[a*b,a,b]])
                assert s.factor(NN.det()-ff**2)==0
                assert NN.adjugate().applyfunc(lambda x:s.factor(x/ff))==s.Matrix([[1,0,0],[-b,b,-a],[0,-a,1]])
        print('012:',name,'--',expected)
    print('All 16 normalized 012 cases checked: squarefree solutions have trivial projective monodromy.')

check_remaining_012()


eps=s.symbols('eps')

def tau_w_family(beta):
    """Polynomial families, beta=2 for W_2,x and beta=-1 for W_1,x."""
    t=beta*eps
    pure=(1+eps*a)*(b-a*a) if beta==2 else (1+eps*a)*b-a*a
    source=s.Matrix([1+eps*a,2*a+beta*eps*b])
    target=s.Matrix([c*c+t*c,c*d+d])
    mix=source*target.T+s.Matrix([0,1])*s.Matrix([c*d,d*d]).T
    result=s.zeros(4);result[0,1]=pure;result[2,3]=(1-t)*c*d*(c+t)
    for i in range(2):
        for j in range(2):result[i,2+j]=s.expand(mix[i,j])
    for i,j in itertools.combinations(range(4),2):result[j,i]=-result[i,j]
    return result

def w_standard(j,r,aa,bb,cc,dd):
    result=s.zeros(4);result[0,1]=aa*bb-1;result[2,3]=j*r*cc*dd
    result[0,2]=-aa*r*cc;result[0,3]=-aa*(r+1)*dd
    result[1,2]=bb*r*cc;result[1,3]=bb*(r+1)*dd+j*aa**(j-1)*cc
    for i,k in itertools.combinations(range(4),2):result[k,i]=-result[i,k]
    return result

def check_tau_w_equivalence(beta,matrix):
    if beta==2:
        j=2;rr=2*eps-1;scale=-1/eps
        coords=s.Matrix([1/(1+eps*a),(1+2*eps*a+eps**2*b)/(1+eps*a),
                         d/c,2/(eps*c)+1/eps**2])
    else:
        j=1;rr=-eps-1;scale=1/eps
        coords=s.Matrix([a+1/eps,eps**3*b-eps**2*a+eps,
                         d/c,1/eps**3-1/(eps**2*c)])
    jac=coords.jacobian(vars)
    difference=scale*jac*matrix*jac.T-w_standard(j,rr,*coords)
    for i,k in itertools.combinations(range(4),2):
        assert s.factor(difference[i,k])==0,(beta,(i,k))
    print('Exact projective equivalence: beta',beta,'-> W',j,'parameter',rr)

tau_families={beta:tau_w_family(beta)for beta in (2,-1)}
for beta,matrix in tau_families.items():
    for i,j,k in itertools.combinations(range(4),3):
        jac=s.expand(sum(matrix[i,l]*s.diff(matrix[j,k],vars[l])+
                         matrix[j,l]*s.diff(matrix[k,i],vars[l])+
                         matrix[k,l]*s.diff(matrix[i,j],vars[l])for l in range(4)))
        assert jac==0,(beta,(i,j,k))
    assert matrix.subs(eps,0)==J.subs({u:1,kappa:1,Acoef:1},simultaneous=True)
    check_tau_w_equivalence(beta,matrix)
print('Both polynomial W families are universally Poisson and specialize exactly to tau.')

if '--certificate' in sys.argv:
    import check_product as p
    aa,bb,cc,dd=[p.variable(i)for i in range(4)]
    ff=p.add(bb,p.mul(aa,aa),-1)
    E=p.vector_sum([(1,p.VX[2]),(2,p.VX[5])])
    W=p.vector_sum([(1,p.VY[1]),(1,p.VY[6])])
    pi=p.sum_objects([(1,{(0,1):ff}),(1,{(2,3):p.mul(p.mul(cc,cc),dd)}),(1,p.wedge(E,W)),(1,p.wedge(p.VX[3],p.VY[7]))])
    assert not p.jacobi(pi)
    assert p.analyze('unipotent tangent boundary',pi,[pi])==(67,15,75,8)
    assert p.rank_certificate(p.parameter_matrix(pi,[]))[0]==14
    # These ranks are not complementary, so modular minors alone are insufficient.
    from sympy.polys.matrices import DomainMatrix
    for mat,rank in [(p.derivative_matrix(pi),67),(p.parameter_matrix(pi,[]),14),(p.parameter_matrix(pi,[pi]),15)]:
        assert DomainMatrix.from_Matrix(s.Matrix(mat)).convert_to(s.QQ).rank()==rank
    print('Exact QQ ranks at tau: J67 / orbit14 / orbit+scale15.')

    def matrix_object(matrix,parameter):
        result={}
        for i,j in itertools.combinations(range(4),2):
            poly=s.Poly(s.expand(matrix[i,j].subs(eps,parameter)),*vars)
            if poly.is_zero:continue
            assert all(co.q==1 for ex,co in poly.terms())
            result[(i,j)]={ex:int(co)for ex,co in poly.terms()}
        return result

    # General points of the two actual families, with complementary J/D ranks.
    for beta,matrix in tau_families.items():
        general=matrix_object(matrix,2)
        direction=matrix_object(matrix.diff(eps),2)
        cert=p.analyze('unipotent W deformation beta='+str(beta),
                       general,[general,direction],expected=16)
        assert cert==({2:(68,16,95,1),-1:(68,16,76,76)}[beta])

    Pplus=matrix_object(tau_families[2].diff(eps),0)
    Pminus=matrix_object(tau_families[-1].diff(eps),0)
    Qplus=matrix_object(tau_families[2].diff(eps,2)/2,0)
    Qminus=matrix_object(tau_families[-1].diff(eps,2)/2,0)
    from fractions import Fraction
    Z=p.vector_sum([(-1,p.VX[6]),(-Fraction(1,2),p.VX[4]),
                    (Fraction(1,2),p.VY[7])])
    L=lambda value:p.lie_derivative(Z,value)
    assert not p.sum_objects([(1,Pplus),(2,Pminus),(-1,L(pi))])
    difference2=p.sum_objects([(1,Qplus),(-4,Qminus),(2,L(Pminus)),
                               (-Fraction(1,2),L(L(pi)))])
    nu=p.sum_objects([(4,difference2)])
    assert all(co.denominator==1 for poly in nu.values()for co in poly.values())
    nu={key:{ex:int(co)for ex,co in poly.items()}for key,poly in nu.items()}
    assert not p.jacobi_derivative(pi,nu)
    jac=p.derivative_matrix(pi)
    tangent=p.parameter_matrix(pi,[pi,Pplus,nu])
    plus=p.parameter_matrix(pi,[pi,Pplus]);minus=p.parameter_matrix(pi,[pi,Pminus])
    assert p.annihilates(jac,tangent)
    obstruction=p.coordinates(p.jacobi(nu),p.TARGET,p.TKEYS)
    augmented=[row+[value]for row,value in zip(jac,obstruction)]
    certificates={
        'full tangent':(tangent,(17,8)),
        'plus branch':(plus,(16,8)),
        'minus branch':(minus,(16,4)),
        'quadratic obstruction':(augmented,(68,36)),
    }
    for name,(matrix,want)in certificates.items():
        rank,rows,cols,det=p.rank_certificate(matrix)
        assert (rank,det)==want,(name,rank,det)
        print('tau contact certificate:',name,'rank >=',rank,'minor mod101 =',det)
    # The 16-column lower bounds alone do not upper-bound each branch derivative.
    for matrix in (plus,minus):
        assert DomainMatrix.from_Matrix(s.Matrix(matrix)).convert_to(s.QQ).rank()==16
    print('Exact first-jet alignment Pplus=-2*Pminus+L_Z(tau).')
    print('The aligned second-jet difference is nu/4, transverse to the common branch tangent.')
    print('Nonzero quadratic obstruction plus the two actual branches certifies the full tacnode germ.')
