"""Exact scalar-form and rank-one-centralizer checks, over QQ.

Complements the geometric horizontal-nilpotent extension proof.
Requires Python 3 and SymPy; run from any directory.
2026-12-06 / v0.24.
"""
import itertools
import sympy as s
from sympy.matrices.normalforms import smith_normal_form

a,b,c,d,lam,u,k=s.symbols('a b c d lam u k')
x=s.symbols('x:8')
U=x[2]+a*x[0]+b*x[4]+a*a*x[6]+a*b*x[7]
V=x[3]+b*x[1]+a*x[5]+a*b*x[6]+b*b*x[7]

def coeffs(expr):
    return s.Poly(s.expand(expr),a,b).coeffs()

for name,f in [('secant',a*b-1),('tangent',b-a*a)]:
    eq=f*(s.diff(U,a)+s.diff(V,b))+(lam-1)*(s.diff(f,a)*U+s.diff(f,b)*V)
    mat,_=s.linear_eq_to_matrix(coeffs(eq),x)
    smith=smith_normal_form(mat,domain=s.QQ.poly_ring(lam))
    normalized=[s.Poly(z,lam).monic().as_expr() if z!=0 else 0
                for z in smith.diagonal()]
    expected=[1,1,1,lam-1,lam-1,(lam-1)*(lam+s.Rational(1,2)),
              (lam-1)*(lam+s.Rational(1,2)),0]
    assert len(normalized)==len(expected)
    assert all(s.expand(z-w)==0 for z,w in zip(normalized,expected))
    assert len(mat.nullspace())==1
    assert len(mat.subs(lam,1).nullspace())==5
    assert len(mat.subs(lam,-s.Rational(1,2)).nullspace())==3
    pairs=[(-s.diff(f,b),s.diff(f,a))]
    if name=='secant':
        pairs += [(a*a,a*b-2),(a*b-2,b*b)]
    else:
        pairs += [(a/2,b),(a*a-b/2,a*b)]
    for uu,vv in pairs:
        assert s.expand(f*(s.diff(uu,a)+s.diff(vv,b))-
                        s.Rational(3,2)*(s.diff(f,a)*uu+s.diff(f,b)*vv))==0
    vector=[s.Matrix([s.Poly(z,a,b).coeff_monomial(m)
                      for z in pair for m in (1,a,b,a*a,a*b,b*b)])
            for pair in pairs]
    assert s.Matrix.hstack(*vector).rank()==3
    print(name+': scalar-form spaces for every lambda certified by Smith form.')

H=s.diag(s.Rational(1,3),s.Rational(1,3),-s.Rational(2,3))
N=s.zeros(3);N[0,1]=1
P=s.zeros(3);P[0,2]=1
Q=s.zeros(3);Q[2,1]=1
assert H*P-P*H==P
assert H*Q-Q*H==-Q
assert P*Q-Q*P==N
for Z in [H,N,P,Q]:assert Z*N-N*Z==s.zeros(3)
zz=s.symbols('z:9');Z=s.Matrix(3,3,zz)
central=s.linsolve(list(Z*N-N*Z)+[s.trace(Z)],zz)
assert len(set().union(*(e.free_symbols for e in next(iter(central)))))==4

gvars=s.symbols('g00 g10 g01 g20 g11 g02')
g=sum(z*m for z,m in zip(gvars,(1,a,b,a*a,a*b,b*b)))
for f in [a*b-1,b-a*a]:
    omega=[s.diff(f,w)/f for w in [a,b]]
    dg=[s.diff(g,w)/f for w in [a,b]]
    for sign,K in [(1,P),(-1,Q)]:
        M=sign*H+u*N
        assert M*K-K*M==K
        G=s.eye(3)+g/f*K
        assert G.det()==1
        for w,om,gg in zip([a,b],omega,dg):
            assert (G.inv()*G.diff(w)+G.inv()*M*G*om-M*om-K*gg).applyfunc(s.factor)==s.zeros(3)
    # The constant conjugations remove the other off-diagonal form.
    for om,gg in zip(omega,dg):
        A=(H+u*N)*om+P*gg
        E=s.eye(3)+k*Q
        expected=H*om+(u*om-k*gg)*N+gg*P+k*om*Q
        assert (E*A*E.inv()-expected).applyfunc(s.factor)==s.zeros(3)
        A=(-H+u*N)*om+Q*gg
        E=s.eye(3)+k*P
        expected=-H*om+(u*om+k*gg)*N+k*om*P+gg*Q
        assert (E*A*E.inv()-expected).applyfunc(s.factor)==s.zeros(3)
print('Centralizer, both constant conjugations, and both rational gauges verified.')

y0,y1,y2=s.symbols('y0 y1 y2');y=s.Matrix([y0,y1,y2])
def beta(A,B):return s.expand(s.det(s.Matrix.hstack(y,A*y,B*y)))
assert beta(H,P)==-y1*y2*y2
assert beta(N,P)==0
assert beta(-H,Q)==0
assert beta(N,Q)==-y1**3

B0,kap=s.symbols('B0 kap')
for name,f in [('secant',a*b-1),('tangent',b-a*a)]:
    bracket=s.diff(f,a)*s.diff(g,b)-s.diff(f,b)*s.diff(g,a)
    variables=gvars+(B0,kap)
    ans=s.linsolve(coeffs(B0*f+bracket-kap),variables)
    if name=='secant':
        expected=s.FiniteSet((gvars[0],0,0,0,gvars[4],0,0,0))
    else:
        expected=s.FiniteSet((gvars[0],-kap,-gvars[3],gvars[3],0,0,0,kap))
    assert ans==expected,(name,ans)
print('The full positive-resonance coefficient equation solved exactly.')

A0=s.symbols('A0');f=b-a*a
JJ=s.zeros(4);JJ[0,1]=f;JJ[2,3]=A0*c*c*d
JJ[0,2]=u*c*c;JJ[0,3]=d+u*c*d
JJ[1,2]=2*a*u*c*c+kap*c*d
JJ[1,3]=2*a*d+2*a*u*c*d+kap*d*d
for i,j in itertools.combinations(range(4),2):JJ[j,i]=-JJ[i,j]
coords=[a,b,c,d]
for i,j,k0 in itertools.combinations(range(4),3):
    jac=sum(JJ[i,h]*s.diff(JJ[j,k0],coords[h])+
            JJ[j,h]*s.diff(JJ[k0,i],coords[h])+
            JJ[k0,h]*s.diff(JJ[i,j],coords[h])for h in range(4))
    assert s.expand(jac)==0
pf=s.expand(JJ[0,1]*JJ[2,3]-JJ[0,2]*JJ[1,3]+JJ[0,3]*JJ[1,2])
assert s.expand(pf-c*d*(A0*f*c+kap*d))==0
assert s.expand(pf.subs(A0,0)-kap*c*d*d)==0
print('Universal positive-resonance Poisson family including the double-line boundary verified.')

# Negative resonance: exact horizontal equation and all source polynomial weights.
nu,h=s.symbols('nu h')
monomials=(1,a,b,a*a,a*b,b*b)
for name,f in [('secant',a*b-1),('tangent',b-a*a)]:
    operator=s.Matrix([[s.Poly(s.diff(f,a)*s.diff(m,b)-s.diff(f,b)*s.diff(m,a),a,b).coeff_monomial(n)
                       for m in monomials]for n in monomials])
    if name=='secant':
        assert sorted(operator.eigenvals().items(),key=lambda z:z[0])==[(-2,1),(-1,1),(0,2),(1,1),(2,1)]
    else:
        assert operator**5==s.zeros(6)
        assert operator**4!=s.zeros(6)
    bracket=s.diff(f,a)*s.diff(g,b)-s.diff(f,b)*s.diff(g,a)
    zero_nu=s.linsolve(coeffs(u*bracket+h*f-kap),gvars+(h,kap))
    if name=='secant':
        assert zero_nu==s.FiniteSet((gvars[0],0,0,0,gvars[4],0,0,0))
    else:
        assert zero_nu==s.FiniteSet((gvars[0],-kap/u,-gvars[3],gvars[3],0,0,0,kap))
    residual=h+u*bracket/f
    for w in (a,b):
        horizontal=s.diff(residual,w)+s.diff(f,w)/f*residual-nu*s.diff(g,w)/f
        assert s.factor(horizontal-s.diff(u*bracket-nu*g+h*f,w)/f)==0
print('Negative resonance: full horizontal equation, secant weights, and tangent nilpotence checked.')

def negative_family(ff,gg,pure_y,semisimple=0):
    matrix_field=s.Matrix([semisimple*c-u*c*c,(semisimple+1)*d-u*c*d])
    nil_field=s.Matrix([0,c])
    uu=-s.diff(ff,b)*matrix_field-s.diff(gg,b)*nil_field
    vv=s.diff(ff,a)*matrix_field+s.diff(gg,a)*nil_field
    result=s.zeros(4);result[0,1]=ff;result[2,3]=pure_y
    for z in range(2):result[0,2+z]=uu[z];result[1,2+z]=vv[z]
    for i,j in itertools.combinations(range(4),2):result[j,i]=-result[i,j]
    return result

def verify_jacobi(result):
    for i,j,k0 in itertools.combinations(range(4),3):
        jac=sum(result[i,l]*s.diff(result[j,k0],coords[l])+
                result[j,l]*s.diff(result[k0,i],coords[l])+
                result[k0,l]*s.diff(result[i,j],coords[l])for l in range(4))
        assert s.expand(jac)==0

def standard_w(j,r,aa,bb,cc,dd,coefficient):
    result=s.zeros(4);result[0,1]=aa*bb-1;result[2,3]=j*r*cc*dd
    result[0,2]=-aa*r*cc;result[0,3]=-aa*(r+1)*dd
    result[1,2]=bb*r*cc
    result[1,3]=bb*(r+1)*dd+j*coefficient*aa**(j-1)*cc
    for i,l in itertools.combinations(range(4),2):result[l,i]=-result[i,l]
    return result

t,sigma=s.symbols('t sigma')
for j in (1,2):
    pp=negative_family(a*b-1,sigma*a**j,j*c*d*(t-u*c),t)
    verify_jacobi(pp)
    change=s.Matrix([a,b,c/(t-u*c),d/(t-u*c)])
    differential=change.jacobian(coords)
    assert all(s.factor(e)==0 for e in differential*pp*differential.T-standard_w(j,t,*change,sigma))
    ft=b+t*t*b*b-a*a
    pa=1+2*t*(a+t*b);pb=1+2*t*(-a+t*b)
    gg=s.cancel(sigma*(pa**j-1)/(2*j*t))
    assert s.Poly(gg,a,b,t,sigma).as_expr()==s.expand(gg)
    assert s.expand((1+2*t*t*b)*s.diff(gg,a)+2*a*s.diff(gg,b)-sigma-2*j*t*gg)==0
    pp=negative_family(ft,gg,-2*j*u*t*c*c*d)
    verify_jacobi(pp)
    change=s.Matrix([pa,pb,c,d]);differential=change.jacobian(coords)
    wanted=negative_family(a*b-1,2*sigma*t/j*a**j,-j*u*c*c*d).subs({a:pa,b:pb},simultaneous=True)
    assert all(s.factor(e)==0 for e in differential*pp*differential.T/(2*t)-wanted)
    zero=pp.subs(t,0).applyfunc(s.expand)
    assert zero==negative_family(b-a*a,sigma*a,0).applyfunc(s.expand)
    pf=s.expand(zero[0,1]*zero[2,3]-zero[0,2]*zero[1,3]+zero[0,3]*zero[1,2])
    assert pf==-u*sigma*c**3
    print('Negative j='+str(j)+': all Jacobi equations, W coordinate map, and common triple-line limit verified.')
