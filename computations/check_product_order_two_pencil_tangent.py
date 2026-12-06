"""Exhaust all tangent-source rank-two horizontal pencils in the smooth order-two problem.

2026-12-07 / v0.26. Python 3 + SymPy.  The geometric normalizations give
11 representatives, so every linear elimination here is over QQ.  No generic
parameter specialization or division by an unclassified parameter is used.
"""
import itertools
import sympy as s


a,b,c,d=s.symbols('a b c d')
f=b-a*a
coords=(a,b,c,d)
xs=s.symbols('m0:64')
bs=s.symbols('B0:10')
monomials=[c**i*d**j for i in range(4) for j in range(4-i)]
B=sum(q*m for q,m in zip(bs,monomials))


def E(i,j):
    out=s.zeros(3);out[i,j]=1
    return out


third=s.Rational(1,3)
target=[s.diag(-third,2*third,-third),s.diag(-third,-third,2*third),
        E(1,0),E(2,0),E(1,2),E(2,1),-E(0,1),-E(0,2)]
source=[(a,0),(0,b),(1,0),(0,1),(b,0),(0,a),(a*a,a*b),(a*b,b*b)]
matrices=[sum((xs[8*i+j]*target[j] for j in range(8)),s.zeros(3))for i in range(8)]
U=sum((source[i][0]*matrices[i]for i in range(8)),s.zeros(3))
V=sum((source[i][1]*matrices[i]for i in range(8)),s.zeros(3))


def coeffs(expr,variables=(a,b)):
    return [q for p in expr for q in s.Poly(s.expand(p),*variables).coeffs()]


def gb(equations,variables):
    return s.groebner(equations,*variables,domain=s.QQ,order='lex')


def zero(expr):
    assert all(s.cancel(q)==0 for q in expr)


def bivector(u,v,bb=B):
    yy=s.Matrix([1,c,d]);pu=u*yy;pv=v*yy
    up=(pu[1]-c*pu[0],pu[2]-d*pu[0])
    vp=(pv[1]-c*pv[0],pv[2]-d*pv[0])
    out=s.zeros(4)
    for (i,j),q in zip(itertools.combinations(range(4),2),(f,*up,*vp,bb)):
        out[i,j],out[j,i]=q,-q
    return out


def jacobi(pi):
    return [s.expand(sum(pi[i,l]*s.diff(pi[j,k],coords[l])+
                         pi[j,l]*s.diff(pi[k,i],coords[l])+
                         pi[k,l]*s.diff(pi[i,j],coords[l])for l in range(4)))
            for i,j,k in itertools.combinations(range(4),3)]


def normalization_checks():
    rho,s0,s1,s2,uu,ww=s.symbols('rho s0 s1 s2 uu ww')
    zz,lam=s.symbols('zz lam',nonzero=True)
    sigma=s0+s1*a+s2*b
    G=s.Matrix([[1,0,0],[0,1,0],[uu,ww,zz]])
    for h,weight in ((a,1),(b,2)):
        ell=s.Matrix([[1,h,0]]);vec=s.Matrix([1-rho*h,rho,sigma])
        assert ell*G==ell
        assert (G*vec)[2]==uu*(1-rho*h)+ww*rho+zz*sigma
        T=s.diag(1,lam**(-weight),zz)
        transformed=T*vec.subs({a:a/lam,b:b/lam**2},simultaneous=True)
        wanted=s.Matrix([1-rho*h/lam**weight,rho/lam**weight,
                         zz*(s0+s1*a/lam+s2*b/lam**2)])
        zero(transformed-wanted)
    T=s.Matrix([[1,-uu,0],[0,1,0],[0,0,1]])
    vec=s.Matrix([1-rho*a,rho,sigma])
    transformed=T*vec.subs({a:a-uu,b:b-2*uu*a+uu**2},simultaneous=True)
    wanted=s.Matrix([1-rho*a,rho,s0-uu*s1+uu**2*s2+(s1-2*uu*s2)*a+s2*b])
    zero(transformed-wanted)
    print('Target stabilizer, parabolic translations and weighted scaling identities: PASS')


REPRESENTATIVES=[
    ('a_1_0',a,s.Matrix([1-a,1,0]),6,'flat'),
    ('a_1_b',a,s.Matrix([1-a,1,b]),4,'concurrent'),
    ('a_0_0',a,s.Matrix([1,0,0]),14,'double'),
    ('a_0_a',a,s.Matrix([1,0,a]),11,'ranktwo'),
    ('a_0_b',a,s.Matrix([1,0,b]),11,'flat'),
    ('b_1_0',b,s.Matrix([1-b,1,0]),None,'linear'),
    ('b_1_a',b,s.Matrix([1-b,1,a]),4,'flat'),
    ('b_0_0',b,s.Matrix([1,0,0]),14,'jacobi'),
    ('b_0_a',b,s.Matrix([1,0,a]),11,'flat'),
    ('b_0_b',b,s.Matrix([1,0,b]),11,'jacobi'),
    ('b_0_ab',b,s.Matrix([1,0,a+b]),11,'flat'),
]


def verify_representative(name,h,vec,dimension,outcome):
    ell=s.Matrix([[1,h,0]])
    equations=coeffs(list(ell*V-f*ell.diff(a))+list(ell*U+f*ell.diff(b))+
                     list(V*vec+f*vec.diff(a))+list(U*vec-f*vec.diff(b)))
    solution=s.linsolve(equations,xs)
    if outcome=='linear':
        assert solution==s.EmptySet
        print(name+': inconsistent full linear system: PASS');return
    solution=next(iter(solution));sub=dict(zip(xs,solution))
    free=sorted(set().union(*(q.free_symbols for q in solution)),key=str)
    assert len(free)==dimension
    u=U.subs(sub,simultaneous=True).applyfunc(s.expand)
    v=V.subs(sub,simultaneous=True).applyfunc(s.expand)
    zero(list(ell*v-f*ell.diff(a))+list(ell*u+f*ell.diff(b))+
         list(v*vec+f*vec.diff(a))+list(u*vec-f*vec.diff(b)))
    flat=coeffs(f*(u.diff(a)+v.diff(b))-s.diff(f,a)*u-s.diff(f,b)*v+v*u-u*v)
    flat_gb=gb(flat,free)
    if outcome=='flat':
        assert list(flat_gb)==[1]
        print(name+': flatness is inconsistent: PASS');return
    # Eliminate only degree-one consequences, by rational constant pivots.
    linear=[q for q in flat_gb if s.Poly(q,*free).total_degree()==1]
    linearsol=next(iter(s.linsolve(linear,free)))
    linearsub=dict(zip(free,linearsol))
    remaining=sorted(set().union(*(q.free_symbols for q in linearsol)),key=str)
    u=u.subs(linearsub,simultaneous=True).applyfunc(s.expand)
    v=v.subs(linearsub,simultaneous=True).applyfunc(s.expand)
    flat=[s.expand(q.subs(linearsub,simultaneous=True))for q in flat]
    equations=flat+coeffs(jacobi(bivector(u,v)),coords)
    full_gb=gb(equations,list(bs)+remaining)
    if outcome=='jacobi':
        assert list(full_gb)==[1]
        print(name+': full Jacobi system is inconsistent: PASS');return
    if outcome=='concurrent':
        pure=-c+2*c*c+c*c*d-2*c**3
        expected=[bs[j]-s.Poly(pure,c,d).coeff_monomial(monomials[j])for j in range(10)]
        assert list(full_gb)==list(gb(expected,list(bs)+remaining))
        assert not remaining
        final_sub={}
    elif outcome=='double':
        pure=c*c*d+xs[45]*c**3/2
        expected=[bs[j]-s.Poly(pure,c,d).coeff_monomial(monomials[j])for j in range(10)]
        expected += [xs[17]-s.Rational(1,2),xs[20],xs[21]-xs[45]/2,
                     xs[29]+xs[45]*xs[46]/2,xs[45]*xs[47]-2*xs[46]]
        assert list(full_gb)==list(gb(expected,list(bs)+remaining))
        final_sub={xs[17]:s.Rational(1,2),xs[20]:0,xs[21]:xs[45]/2,
                   xs[29]:-xs[45]**2*xs[47]/4,xs[46]:xs[45]*xs[47]/2}
    else:
        assert outcome=='ranktwo'
        pure=c/2+c*c*d+xs[45]*c**3/2
        expected=[bs[j]-s.Poly(pure,c,d).coeff_monomial(monomials[j])for j in range(10)]
        assert list(full_gb)==list(gb(expected,list(bs)+remaining))
        final_sub={}
    u=u.subs(final_sub,simultaneous=True).applyfunc(s.expand)
    v=v.subs(final_sub,simultaneous=True).applyfunc(s.expand)
    pure=s.expand(pure.subs(final_sub,simultaneous=True))
    zero(jacobi(bivector(u,v,pure)))
    y0,y1,y2=s.symbols('y0 y1 y2');yy=s.Matrix([y0,y1,y2])
    pure_h=sum(cc*y0**(3-i-j)*y1**i*y2**j for (i,j),cc in s.Poly(pure,c,d).terms())
    phi=s.expand(f*pure_h-s.det(s.Matrix.hstack(yy,u*yy,v*yy)))
    ell_h=y0+a*y1
    if outcome=='concurrent':
        L=y2+2*(a+1)*y0+(2*a*a-b-2)*y1
        wanted=-ell_h*(f*ell_h**2+L*L/4)
    elif outcome=='double':
        wanted=xs[47]*ell_h*(xs[45]*y1+2*y2)**2/8
    else:
        wanted=0
    assert s.expand(phi-wanted)==0
    q=s.cancel(phi/ell_h)
    assert s.det(s.hessian(q,yy)/2).expand()==0
    print(name+': complete Poisson solution ideal and degenerate residual determinant: PASS')


def main():
    normalization_checks()
    for representative in REPRESENTATIVES:
        verify_representative(*representative)
    print('All 11 tangent-source pencil representatives exhausted; no smooth residual conic.')


if __name__=='__main__':
    main()
