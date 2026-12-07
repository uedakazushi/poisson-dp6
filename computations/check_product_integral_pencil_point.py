"""All rank-two linear horizontal singular points in the degree-three input.

2026-12-07 / v0.29. Python 3 + SymPy. All 64 mixed and ten pure coefficients
are retained. Exact ideal equalities give two G_m x A^3 normal-form families;
actual Poisson degenerations and ambient Jacobian minors certify J membership.
The boundary spectrum is a necessary condition from the proved Smith table.
"""
import itertools
import sympy as s
import check_product_order_two_pencil_tangent as base
import check_product as sparse

a,b,c,d=base.coords
y=s.symbols('y0:3');Y=s.Matrix(y);x=base.xs
p=s.symbols('p',nonzero=True);h,j,k=s.symbols('h j k')
t,w=s.symbols('t w')
Bhom=sum(q*y[0]**(3-i-r)*y[1]**i*y[2]**r
         for q,(i,r) in zip(base.bs,[(i,r)for i in range(4)for r in range(4-i)]))


def zero(expressions):
    assert all(s.cancel(q)==0 for q in expressions)


def normal(kind):
    if kind=='secant':
        U=s.Matrix([[a,-2,-a*j+2*h],[0,-a,a*h+1/p],[0,0,0]])
        V=s.Matrix([[a*j*p+b,-j*p,-a*j*j*p-2*b*j+2*h*j*p+k],
                    [a*h*p+1,-h*p,a*k-b*h+h*h*p-j],
                    [a*p,-p,-a*j*p-b+h*p]])
        B=d*(c-h*d)*(1-j*d);f=a*b-1
    else:
        U=s.Matrix([[-1,0,(h*p+3)/(2*p)],[-2*a,1,a*h-j/p],[0,0,0]])
        V=s.Matrix([[a*(h*p-1)/2,-(h*p+3)/2,
                     -(a*h*h*p*p-4*a*h*p+3*a-4*h*j*p+4*j-4*k*p)/(4*p)],
                    [a*j-b,-a-j,a*k+b*h/2-3*b/(2*p)+j*j/p],
                    [a*p,-p,-(a*h*p-3*a-2*j)/2]])
        B=d*((1-h*d/2)**2-d*d/(4*p*p));f=b-a*a
    return U,V,B,f


def bivector(U,V,B,f):
    base.f=f
    return base.bivector(U,V,B)


def homogenize(B):
    return s.expand(sum(co*y[0]**(3-i-r)*y[1]**i*y[2]**r
                        for (i,r),co in s.Poly(B,c,d).terms()))


def boundary_equations(U,V,f,kind):
    RC=(-U/s.diff(f,b)).subs(b,1/a if kind=='secant' else a*a)
    RC=RC.applyfunc(s.cancel)
    RL=((w*U-V)/(t*f)).subs({a:1/t,b:w/t},simultaneous=True)
    RL=RL.applyfunc(lambda q:s.limit(q,t,0))
    conditions=[s.trace(RC*RC)-2,RC.det(),s.trace(RL*RL)-2,RL.det()]
    return base.coeffs([s.fraction(s.cancel(q))[0]for q in conditions],(a,w))


def final_substitution(kind):
    if kind=='secant':
        return {x[43]:p,x[20]:1/p,x[4]:h,x[7]:j,x[44]:k,
                x[42]:p*h,x[41]:-2*p*j,x[47]:p*j*j,x[28]:p*h*h-j,
                x[31]:-2*p*h*j-k,base.bs[3]:h*j,base.bs[2]:-h,
                base.bs[6]:-j,x[12]:-h,x[15]:2*j,x[22]:2,x[23]:-2*h,
                x[50]:0,x[52]:0,x[17]:0,x[36]:0,x[39]:0,x[49]:0,
                x[55]:0,x[60]:0,x[63]:0}
    return {x[43]:p,x[4]:h,x[42]:j,x[44]:k,x[41]:2-p*h,
            x[23]:-3/(2*p)-h/2,x[47]:3/(4*p)-h+p*h*h/4,
            x[20]:-j/p,x[28]:j*j/p,x[31]:(1-p*h)*j/p-k,
            base.bs[3]:(h*h-1/p**2)/4,base.bs[2]:-h,
            x[12]:h/2-3/(2*p),x[17]:1,base.bs[6]:0,
            x[15]:0,x[22]:0,x[36]:0,x[39]:0,x[49]:0,x[50]:0,
            x[52]:0,x[55]:0,x[60]:0,x[63]:0,x[7]:0}


def exhaust(kind,K,survives):
    f=a*b-1 if kind=='secant' else b-a*a
    equations=base.coeffs(list(base.V*K+f*K.diff(a)-s.diff(f,a)*K)+
                          list(base.U*K-f*K.diff(b)+s.diff(f,b)*K))
    solution=next(iter(s.linsolve(equations,x)))
    sub=dict(zip(x,solution))
    free=sorted(set().union(*(q.free_symbols for q in solution)),key=str)
    assert len(free)==25
    U=base.U.subs(sub,simultaneous=True);V=base.V.subs(sub,simultaneous=True)
    Phi=s.expand(f*Bhom-s.det(s.Matrix.hstack(Y,U*Y,V*Y)))
    gradient=[s.diff(Phi,z).subs(dict(zip(y,K)),simultaneous=True)for z in y]
    vars0=list(base.bs)+free
    linear=base.coeffs(gradient)
    assert all(s.Poly(q,*vars0).total_degree()<=1 for q in linear)
    solution2=s.linsolve(linear,vars0)
    if not survives:
        assert solution2==s.EmptySet
        print(kind+', K='+str(list(K))+': full horizontal and singular-point linear system inconsistent: PASS')
        return
    solution2=next(iter(solution2));sub2=dict(zip(vars0,solution2))
    free2=sorted(set().union(*(q.free_symbols for q in solution2)),key=str)
    assert len(free2)==26
    U=U.subs(sub2,simultaneous=True).applyfunc(s.expand)
    V=V.subs(sub2,simultaneous=True).applyfunc(s.expand)
    B=Bhom.subs(sub2,simultaneous=True).subs({y[0]:1,y[1]:c,y[2]:d})
    jacobi=base.coeffs(base.jacobi(bivector(U,V,B,f)),base.coords)
    residue=boundary_equations(U,V,f,kind)
    final=final_substitution(kind)
    reverse={p:x[43],h:x[4],j:x[7]if kind=='secant' else x[42],k:x[44]}
    expected=[s.fraction(s.cancel(q-s.sympify(final[q]).subs(reverse,simultaneous=True)))[0]
              for q in free2]
    expected=[q for q in expected if q!=0]
    G=s.groebner(jacobi+residue,*free2,domain=s.QQ,order='grevlex')
    H=s.groebner(expected,*free2,domain=s.QQ,order='grevlex')
    assert list(G)==list(H)
    # The displayed graph equations force p != 0; no generic specialization.
    if kind=='secant':
        assert H.reduce(x[20]*x[43]-1)[1]==0
    else:
        assert H.reduce((x[23]+x[4]/2)*x[43]+s.Rational(3,2))[1]==0
    UU,VV,BB,ff=normal(kind)
    zero(list(U.subs(final,simultaneous=True)-UU)+
         list(V.subs(final,simultaneous=True)-VV)+[B.subs(final,simultaneous=True)-BB])
    point=bivector(UU,VV,BB,ff)
    zero(base.jacobi(point))
    zero(list(VV*K+ff*K.diff(a)-s.diff(ff,a)*K)+
         list(UU*K-ff*K.diff(b)+s.diff(ff,b)*K))
    phi=s.expand(ff*homogenize(BB)-s.det(s.Matrix.hstack(Y,UU*Y,VV*Y)))
    zero([s.diff(phi,z).subs(dict(zip(y,K)),simultaneous=True)for z in y])
    zero(boundary_equations(UU,VV,ff,kind))
    print(kind+': exact full Jacobi plus both boundary spectra ideal; G_m x A^3 normal form: PASS')


def degenerations():
    # Rank-three secant family from the preceding theorem, followed by diag(1,1,t).
    rr=-t;hh=2-t*k
    U3=s.Matrix([[a*(hh-1),-hh,0],
                  [a*a*(hh-2)+b*rr,-a*(hh-1),-rr],
                  [a*b*hh-1,-b*hh,0]])
    V3=s.Matrix([[b*(hh-1),0,2-hh],
                  [a*b*(hh-2)+1,0,-a*(hh-2)],
                  [b*b*hh-a/rr,1/rr,-b*(hh-1)]])
    T=s.diag(1,1,t)
    Ut=(T*U3*T.inv()).applyfunc(s.cancel)
    Vt=(T*V3*T.inv()).applyfunc(s.cancel)
    Bt=c*d-t
    for q in list(Ut)+list(Vt)+[Bt]:s.Poly(q,a,b,c,d,t,k)
    U,V,B,f=normal('secant');rule={p:1,h:0,j:0}
    zero(list(Ut.subs(t,0)-U.subs(rule))+list(Vt.subs(t,0)-V.subs(rule))+[Bt.subs(t,0)-B.subs(rule)])
    zero(base.jacobi(bivector(Ut,Vt,Bt,f)))
    print('Secant: polynomial Poisson degeneration of the known rank-three J family, all six coefficients: PASS')
    # Tangent family as an actual pullback of the secant family.
    U,V,B,f=normal('secant')
    source={a:1+2*t*(a+t*b),b:1+2*t*(-a+t*b)}
    source.update({p:-1,h:0,j:0,k:2+2*k*t})
    US=U.subs(source,simultaneous=True);VS=V.subs(source,simultaneous=True)
    M=s.Matrix([[1,0,-s.Rational(1,2)],[1,2*t,s.Rational(1,2)],[0,0,1]])
    Ut=(M.inv()*(US-VS)*M/2).applyfunc(s.cancel)
    Vt=(M.inv()*(US+VS)*M/(2*t)).applyfunc(s.cancel)
    Bt=d*(1-d/2)*(1+2*t*c+d/2);ft=b+t*t*b*b-a*a
    for q in list(Ut)+list(Vt)+[Bt]:s.Poly(q,a,b,c,d,t,k)
    U,V,B,f=normal('tangent');rule={p:-1,h:0,j:0}
    zero(list(Ut.subs(t,0)-U.subs(rule))+list(Vt.subs(t,0)-V.subs(rule))+[Bt.subs(t,0)-B.subs(rule)])
    zero(base.jacobi(bivector(Ut,Vt,Bt,ft)))
    # Pure coefficients of the full pullback, including the scalar 2t.
    A=s.Matrix([1+2*t*(a+t*b),1+2*t*(-a+t*b)])
    assert s.cancel(2*t*(A[0]*A[1]-1)/A.jacobian((a,b)).det()-ft)==0
    MY=M*Y
    assert s.expand(2*t*MY[0]*MY[1]*MY[2]/M.det()-homogenize(Bt))==0
    print('Tangent: polynomial global Poisson pullback degeneration from the secant J family, all six coefficients: PASS')


def smooth_points():
    expected={'secant':85,'tangent':98}
    for kind,pp in [('secant',1),('tangent',-1)]:
        U,V,B,f=normal(kind);rule={p:pp,h:0,j:0,k:0}
        P=bivector(U.subs(rule),V.subs(rule),B.subs(rule),f)
        point={ij:{ex:int(co)for ex,co in s.Poly(s.expand(4*P[ij]),a,b,c,d).terms()if co}
               for ij in itertools.combinations(range(4),2)}
        point={ij:co for ij,co in point.items()if co}
        assert not sparse.jacobi(point)
        sparse.coordinates(point)  # exact global-basis membership
        certificate=sparse.rank_certificate(sparse.derivative_matrix(point))
        assert certificate[0]==65
        if expected[kind] is not None:assert certificate[3]==expected[kind]
        print(kind+': ambient Jacobi minor of size 65, mod101='+str(certificate[3])+': PASS')
    print('Together with the proved 19-dimensional J membership, these are smooth points with a unique ambient component.')


def main():
    for kind,K,good in [
        ('secant',[1,a,0],True),('secant',[1,a-b,0],False),
        ('secant',[a-1,b-1,0],False),('tangent',[1,a,0],True),
        ('tangent',[1,b,0],False),('tangent',[a,b,0],False)]:
        exhaust(kind,s.Matrix(K),good)
    degenerations();smooth_points()
    print('PASS: every degree-three integral-residual input with rank-two linear K lies in J.')


if __name__=='__main__':main()
