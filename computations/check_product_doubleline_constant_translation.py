"""The entire constant E10 boundary with translation residue C=(c,1).

2026-12-08 / v0.53. Python 3 + SymPy. All 48 mixed and 10 second-pure
coefficients are retained. Constant rational pivots are distinguished from
closed-point pure-power steps. Exact transformations and Poisson families
assign all residual branches using independently proved semisimple and
independent-boundary results. No saved symbolic input is required.
"""
import argparse
import sympy as s
import check_product_doubleline_nonzero_boundary as common
from check_product_doubleline_minimal_constant import reduce_constants, rational_multiple_present
from check_product_doubleline_highest_proportional import move

g,base,regular=common.g,common.base,common.regular
a,b,c,d=base.coords



def translation_closed_slice():
    fixed=dict.fromkeys(base.xs[16:24]+base.xs[32:40],0)
    fixed[base.xs[18]]=1
    U,V=base.U.subs(fixed,simultaneous=True),base.V.subs(fixed,simultaneous=True)
    eq=base.coeffs(base.jacobi(regular.pi_matrix(U,V,base.B)),base.coords)
    assert len(eq)==166
    U,V,B,free,eq=regular.row_reduce(U,V,base.B,eq)
    assert (len(free),len(eq))==(37,83)
    fixed_C={base.xs[25]:0,base.xs[26]:0,base.xs[28]:0,base.xs[27]:1}
    U,V,B,free,eq=reduce_constants(U.subs(fixed_C),V.subs(fixed_C),B.subs(fixed_C),
                                   [s.expand(f.subs(fixed_C)) for f in eq])
    assert (len(free),len(eq))==(13,43)
    assert rational_multiple_present(eq,base.xs[9]**2)
    zero={base.xs[9]:0}
    result=reduce_constants(U.subs(zero),V.subs(zero),B.subs(zero),
                             [s.expand(f.subs(zero)) for f in eq])
    U,V,B,free,eq=result
    assert (len(free),len(eq))==(12,38)
    q,j,p,t,r,u,y,w,z,v,x,k=s.symbols('q j p t r u y w z v x k')
    variables=(q,j,p,t,r,u,y,w,z,v,x,k)
    rule=dict(zip([base.xs[i] for i in (0,11,2,3,4,40,41,42,43,44,45,47)],variables))
    assert set(rule)==set(free)
    U,V,B=[value.subs(rule,simultaneous=True) for value in (U,V,B)]
    eq=[s.expand(f.subs(rule,simultaneous=True)) for f in eq]
    C=s.Matrix(3,3,[s.Poly(f,a,b).coeff_monomial(1) for f in V])
    base.zero(g.field(C)-s.Matrix([c,1]))
    coefficient=lambda matrix,mon: s.Matrix(3,3,[
        s.Poly(f,a,b).coeff_monomial(mon) for f in matrix])
    base.zero(coefficient(U,a)-g.projective(p0=p,p1=q,p2=r,q0=t,q2=j+x))
    base.zero(coefficient(V,b)-g.projective(p0=-p+r-u,p2=-r-k,q0=j))
    base.zero(coefficient(V,a)-g.projective(p0=w,p1=u,p2=v,p4=k,q0=z,q1=x,q2=y))
    base.zero([B-(-c*((j+x)*d+t)+k*d*d+(r+y+3*k)*d+p+u+y+z+3*k)])
    # The full equations uniquely determine the highest coefficients via
    # (2+ad_C)K=[D,P] and (2+ad_C)L=[N,K]+[D,H].
    basis=s.Matrix.hstack(*[s.Matrix(list(matrix)) for matrix in base.target])
    rows=basis.T.rref()[1]
    operator=s.Matrix.hstack(*[s.Matrix(list(2*matrix+common.comm(C,matrix)))
                               for matrix in base.target])
    action=basis[list(rows),:].inv()*operator[list(rows),:]
    assert action.det()==144
    result=U,V,B,variables,eq
    print('Full58 -> 37/83 -> translation13/43; pure m9^2 -> 12/38: PASS',flush=True)
    return result


def W(q,t,s0=0):
    return g.six([a,1+q*a*c,a*t,c,1+s0*(d-t*b),-t*c])



def T(q,s0=0):
    return g.six([a,1+q*a*c,q*a*d,c,1+s0*d+q*a*c,-q*c*d])



def R(p,r,v,w):
    return g.six([a,1+a*(p+r*d),0,
                  c+b*(r-p-r*d)+a*(v*d+w),1,r*d+p])



def compact(p,t,u,y,w,z,v,j):
    p,t,u,y,w,z,v,j=map(s.sympify,(p,t,u,y,w,z,v,j))
    kk=-(p*u+t*v)/3
    ll=(p*j-t*y)/2
    D=g.projective(p0=p,q0=t)
    C=g.projective(p1=1,q0=1)
    H=g.projective(p0=-p-u,q0=j)
    P=g.projective(p0=w,p1=u,p2=v,q0=z,q1=-j,q2=y)
    K=g.projective(p0=kk,q0=ll)
    U,V=common.matrices(base.E(1,0),s.zeros(3),D,C,H,P,K,s.zeros(3))
    B=-t*c+y*d+p+u+y+z
    equations=[p*(j-t),3*t*p+2*t*u+(2*j-t)*y,
        (2*t-j)*v-2*p*y,(p+y)*ll-2*t*kk,
        u*kk+v*ll,-j*kk+y*ll,
        2*p*z-p*(u+y)-(u+y)**2-(2*t-j)*w-kk]
    return regular.pi_matrix(U,V,B),equations,(D,C,H,P,K,kk,ll)



def check_closed(result, show=False):
    U,V,B,variables,eq=result
    q,j,p,t,r,u,y,w,z,v,x,k=variables
    # Contradiction on k!=0; each step uses an explicitly present residual.
    assert rational_multiple_present(eq,q*q*k)
    assert rational_multiple_present(eq,r*k)
    ce=[s.expand(f.subs({q:0,r:0})) for f in eq]
    assert rational_multiple_present(ce,k*(j+x))
    ce=[s.expand(f.subs(j,-x)) for f in ce]
    assert rational_multiple_present(ce,k*(p-3*k))
    ce=[s.expand(f.subs(p,3*k)) for f in ce]
    assert rational_multiple_present(ce,t*k*k)
    ce=[s.expand(f.subs(t,0)) for f in ce]
    assert rational_multiple_present(ce,x*k*k)
    ce=[s.expand(f.subs(x,0)) for f in ce]
    gb=s.groebner(ce,u,y,z,k,domain=s.QQ)
    assert gb.reduce(k**3)[1]==0
    if show: print("k!=0 residual Groebner basis:",list(gb),flush=True)
    eq0=[s.expand(f.subs(k,0)) for f in eq]
    for expression in (q*q*r,j*(j+x),x*(q-j-x)):
        assert rational_multiple_present(eq0,expression)
    pi=regular.pi_matrix(U,V,B)
    # q!=0,x=0.
    first={k:0,r:0,j:0,x:0}
    fe=[s.expand(f.subs(first)) for f in eq]
    for expression in (q*y,q*q*v,q*q*(p+u)):
        assert rational_multiple_present(fe,expression)
    first.update({y:0,v:0,u:-p})
    fe=[s.expand(f.subs(first,simultaneous=True)) for f in eq]
    assert rational_multiple_present(fe,q*z+p*t)
    first[z]=-p*t/q
    fe=[s.factor(f.subs(first,simultaneous=True)) for f in eq]
    nums=[s.fraction(s.cancel(f))[0] for f in fe]
    gb=s.groebner(nums,q,t,p,w,domain=s.QQ)
    assert gb.reduce(q*q*(p*p+q*w))[1]==0
    first[w]=-p*p/q
    base.zero([f.subs(first,simultaneous=True) for f in eq])
    phi=[a,b+p*a/q,c+p/q,d]
    inv=[a,b-p*a/q,c-p/q,d]
    base.zero(move(pi.subs(first,simultaneous=True),phi,inv)-W(q,t))
    # q!=0,x=q.
    second={k:0,r:0,j:0,x:q}
    se=[s.expand(f.subs(second,simultaneous=True)) for f in eq]
    for expression in (q*v,q*(p+u),q*(y-u)):
        assert rational_multiple_present(se,expression)
    second.update({v:0,u:-p,y:-p})
    se=[s.expand(f.subs(second,simultaneous=True)) for f in eq]
    assert rational_multiple_present(se,q*(q*z-p*(q-t)))
    assert rational_multiple_present(se,p*p+q*w)
    second.update({z:p*(1-t/q),w:-p*p/q})
    base.zero([f.subs(second,simultaneous=True) for f in eq])
    phi=[a,b+p*a/q,c+p/q,d+t/q]
    inv=[a,b-p*a/q,c-p/q,d-t/q]
    base.zero(move(pi.subs(second,simultaneous=True),phi,inv)-T(q))
    # q=0 implies (j+x)^2=0 from the two quadratic rows, hence x=-j.
    third={k:0,q:0,x:-j}
    te=[s.expand(f.subs(third,simultaneous=True)) for f in eq]
    for expression in (j*r,r*y,r*(j+2*t)):
        assert rational_multiple_present(te,expression)
    third.update({j:0,t:0,y:0,x:0})
    te=[s.expand(f.subs(third,simultaneous=True)) for f in eq]
    assert rational_multiple_present(te,r*u*u)
    third[u]=0
    te=[s.expand(f.subs(third,simultaneous=True)) for f in eq]
    assert rational_multiple_present(te,r*z)
    third[z]=0
    base.zero([f.subs(third,simultaneous=True) for f in eq])
    base.zero(pi.subs(third,simultaneous=True)-R(p,r,v,w))
    print('Full closed translation support: k=0; q!=0 two normal families W/T; '
          'q=0,r!=0 exactly R: PASS',flush=True)
    return pi,variables,eq



def check_compact(result):
    p,t,u,y,w,z,v,j=s.symbols('p t u y w z v j')
    pi,E,data=compact(p,t,u,y,w,z,v,j)
    D,C,H,P,K,kk,ll=data
    F,Q=common.conditions(base.E(1,0),s.zeros(3),D,C,H,P,K,s.zeros(3),pi[2,3])
    for mon,matrix in F.items():
        if mon!=(3,0):base.zero(matrix)
    base.zero(g.field(F[(3,0)])+s.Matrix([E[4],E[5]]))
    for name in ('N','M','C','L'):base.zero([Q[name]])
    base.zero([Q['D']-E[0],2*Q['H']-E[1]-E[0],Q['K']-E[3],
               Q['P']-((-E[1]-3*E[0])*c/2-E[2]*d+E[6])])
    # The displayed K follows uniquely from F20 in every old q=r=k=0 point.
    U,V,B,variables,eq=result
    q0,j0,p0,t0,r0,u0,y0,w0,z0,v0,x0,k0=variables
    rule={q0:0,r0:0,k0:0,x0:-j,j0:j,p0:p,t0:t,u0:u,y0:y,w0:w,z0:z,v0:v}
    old=regular.pi_matrix(U,V,B).subs(rule,simultaneous=True)
    difference=s.expand(old[0,2]-pi[0,2])/a**2
    oldK=s.Matrix(3,3,[s.Poly(f,a,b).coeff_monomial(a*a)
                       for f in U.subs(rule,simultaneous=True)])
    old_F20=common.comm(D,P)+common.comm(oldK,C)-2*oldK
    base.zero(g.field(old_F20)+s.Matrix([3*difference,0]))
    # Replacing K by its F20 value makes all six coefficients identical.
    base.zero([old[0,1]-pi[0,1],old[0,3]-pi[0,3],old[1,3]-pi[1,3],
               old[2,3]-pi[2,3],old[1,2]-pi[1,2]-a*b*difference])
    print('q=r=0: complete eight-parameter model, unique K from F20, '
          'and exact seven necessary/sufficient scalar equations: PASS',flush=True)



def check_cases():
    p,t,u,y,w,z,v,j=s.symbols('p t u y w z v j')
    pi,E,data=compact(p,t,u,y,w,z,v,j)
    kk,ll=data[-2:]
    # t*y!=0: independence uses only a two-by-two constant evaluation.
    BB=pi[2,3]
    inv=[c,d,(y*b+p+u+y+z-a)/t,b]
    moved=-move(pi,[BB,d,a,b],inv)/t
    base.zero([moved[0,1]-a])
    boundary=s.Matrix([moved[0,2],moved[0,3]]).subs(a,0)
    base.zero(boundary.diff(b,2))
    values=boundary.subs({c:0,d:0})
    base.zero(values-s.Matrix([-1,-(y*b+p+u+z)/t]))
    base.zero([values.subs(b,0).row_join(values.diff(b)).det()-y/t])
    # t=0,y!=0: j=p=0 and u=-y, then exact exchange to R.
    base.zero([E[1].subs(t,0)-2*j*y,E[2].subs({t:0,j:0})+2*p*y,
               E[6].subs({t:0,j:0,p:0})+(u+y)**2])
    branch=pi.subs({t:0,j:0,p:0,u:-y},simultaneous=True)
    base.zero(base.jacobi(branch))
    alpha=w/y-v*z/y**2
    phi=[y*d+z,c,b+alpha*a+alpha/y,y*a]
    inv=[d/y,c-alpha*d/y-alpha/y,b,(a-z)/y]
    base.zero(-move(branch,phi,inv)/y-R(0,1/y,v/y**3,0))
    # t!=0,y=0: p!=0 leads to contradiction p^2*t=0.
    base.zero([E[1].subs(y,0)-t*(3*p+2*u)])
    base.zero([E[3].subs({y:0,u:-3*p/2,j:t,v:0},simultaneous=True)+p*p*t/2])
    base.zero([E[3].subs({y:0,p:0,u:0})-2*t*t*v/3])
    rule={y:0,p:0,u:0,v:0}
    base.zero([f.subs(rule) for f in E[:6]])
    base.zero([E[6].subs(rule)+(2*t-j)*w])
    # t=y=0: pu^2=0 is the sole further closed-point operation.
    small=[p*j,p*u,j*v,2*p*z-u*u+j*w]
    raw=[s.expand(f.subs({t:0,y:0})) for f in E]
    variables=(p,u,j,v,w,z)
    gb=s.groebner(raw,*variables,domain=s.QQ)
    assert gb.reduce(p*u*u)[1]==0
    assert list(s.groebner(raw+[p*u],*variables,domain=s.QQ))==list(
        s.groebner(small,*variables,domain=s.QQ))
    base.zero(pi.subs({t:0,y:0,j:0,u:0,z:0},simultaneous=True)-R(p,0,v,w))
    print('Compact translation slice: independent boundary, exchange to R, '
          't-nonzero contradiction and exact constant-pure closed ideal: PASS',flush=True)



def check_pencils():
    q,t,s0,p,r,v,w,h,j,beta,u=s.symbols('q t s p r v w h j beta u')
    for pi,params in [(W(q,t,s0),(q,t,s0)),(T(q,s0),(q,s0)),(R(p,r,v,w),(p,r,v,w))]:
        base.zero(base.jacobi(pi));g.globality(pi,params)
    shifted_W=move(W(q,t,s0),[a,b,c,d/t+1/(t*s0)],[a,b,c,t*d-1/s0])
    base.zero(shifted_W-g.six([a,1+q*a*c,a,c,s0*(d-b),-c]))
    shifted_T=move(T(q,s0),[a,b,c,d+1/s0],[a,b,c,d-1/s0])
    base.zero(shifted_T-g.six([a,1+q*a*c,a*q*(d-1/s0),c,
                             s0*d+q*a*c,-q*c*(d-1/s0)]))
    # R normalization is exact for every r!=0, without restrictions on p,v,w.
    normalized=move(R(p,r,v,w),[r*a,b,c/r,d+p/r],[a/r,b,r*c,d-p/r])
    vv=v/r**2;ww=w/r**2-v*p/r**3;gamma=-vv/2
    normalized=move(normalized,[a,b+gamma*a,c+gamma,d],[a,b-gamma*a,c-gamma,d])
    hk=ww+vv/2
    base.zero(normalized-R(0,1,0,hk))
    R_pencil=g.six([a,1+a*d,0,c+b*(1-d+s0*d)+h*a,1+s0*d,d+s0*d*d])
    base.zero(base.jacobi(R_pencil));g.globality(R_pencil,(h,s0))
    shifted_R=move(R_pencil,[a,b,c,d+1/s0],[a,b,c,d-1/s0])
    base.zero(shifted_R-g.six([a,1-a/s0+a*d,0,
         c+b/s0+(s0-1)*b*d+h*a,s0*d,d*(s0*d-1)]))
    # This is exactly A_(h0=1/s0,r=1,x=h,sigma=s0,F0=0), the already
    # independently certified Q_y^(4) subfamily of the semisimple slice.
    print('W/T/R universal Jacobi/globality, all legal normalizations, '
          'and semisimple/Psi/A-zero identifications: PASS',flush=True)

    # Remaining t!=0,y=0 branch, with w(2t-j)=0.
    w0,z0=s.symbols('w0 z0')
    original=g.six([a,1,a*t,c+a*w0,1+j*b+a*(-j*c+z0),-t*c+z0])
    normalized=move(original,[a,b-z0*a/t,c-z0/t,d],
                     [a,b+z0*a/t,c+z0/t,d])
    base.zero(normalized-g.six([a,1,a*t,c+a*w0,1+j*b-a*j*c,-t*c]))
    pencil=g.six([a,1,a*t,c+a*w0,1+s0*d+j*b-a*(j+s0*t)*c,-t*c])
    for rule in ({w0:0},{j:2*t}):
        base.zero(base.jacobi(pencil.subs(rule)))
    g.globality(pencil,(t,w0,j,s0))
    changed=move(pencil,[a,b,c,d/t+1/(t*s0)],[a,b,c,t*d-1/s0])
    base.zero(changed-g.six([a,1,a,c+a*w0,s0*d+j*b/t-a*(j/t+s0)*c,-c]))
    print('t!=0,y=0: exact normalization and all-parameter admissible '
          'semisimple t-nonzero pencil: PASS',flush=True)

    # Constant-pure j!=0: an exact deformation into the already proved
    # nonzero-j semisimple branch. Its formulas retain beta=0.
    E=g.six([a,1,0,c-u*b+a*(u*c+s0*u*u*d/j+(u*u-2*s0*u*beta)/j),
             1+s0*d+j*b+a*(-j*c-s0*u*d+(1+s0)*beta-u),beta])
    base.zero(base.jacobi(E));g.globality(j*E,(u,j,beta,s0))
    changed=move(E,[a,b,c,d+1/s0],[a,b,c,d-1/s0])
    base.zero([changed[0,1]-a,changed[0,2]-1,changed[0,3],
               changed[1,2].subs({a:0,b:0})-c,
               changed[1,3].subs({a:0,b:0})-s0*d])
    # Constant-pure j=0 is a genuine algebraic limit of the same family,
    # even when v!=0. For v*beta!=0 this rational curve is regular at s=0.
    us=2*s0*beta*v/(v-w*s0)
    js=4*s0**3*beta**2*v/(v-w*s0)**2
    base.zero([js*v-s0*us*us,js*w-us*us+2*s0*us*beta])
    curve=g.six([a,1,0,c-us*b+a*(us*c+v*d+w),
                 1+s0*d+js*b+a*(-js*c-s0*us*d+(1+s0)*beta-us),beta])
    base.zero(curve-E.subs({u:us,j:js},simultaneous=True))
    base.zero(base.jacobi(curve))
    g.globality(((v-w*s0)**2*curve).applyfunc(s.cancel),(v,w,beta,s0))
    base.zero(curve.subs(s0,0)-g.six([a,1,0,c+a*(v*d+w),1+a*beta,beta]))
    print('Constant-pure branches: exact j!=0 semisimple deformation and '
          'regular-at-zero curve for the entire j=0 family by density: PASS',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates',action='store_true')
    args=parser.parse_args()
    result=translation_closed_slice()
    check_closed(result,args.certificates)
    check_compact(result)
    check_cases()
    check_pencils()
    print('All translation-residue closed points are covered by the finite geometric cases: PASS')


if __name__=='__main__':
    main()
