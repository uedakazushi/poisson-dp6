"""Constant simple row: a 15-dimensional component and exhaustive affine extensions.

2026-12-07 / v0.29. Python 3 + SymPy and the existing global 84-basis engine.
All identities are exact; finite-field minors certify lower bounds, paired with
an exact JD=0 to obtain equality. The both-linear row case is handled separately by
check_product_order_two_both_linear.py.
"""
import itertools
import sympy as s
import check_product as engine
import check_product_order_two_pencil_tangent as base
from check_product_cubic_connection_component import integer_matrix

a,b,c,d=base.coords
coords=(a,b,c,d); f=b-a*a
r,k=s.symbols('r k')

def zero(expr):
    assert all(s.cancel(q)==0 for q in expr)

def biv(u,v,B,ff=f):
    P=s.zeros(4)
    for (i,j),q in zip(itertools.combinations(range(4),2),(ff,*u,*v,B)):
        P[i,j],P[j,i]=q,-q
    return P

def pf(P):
    return s.expand(P[0,1]*P[2,3]-P[0,2]*P[1,3]+P[0,3]*P[1,2])

def lift(u):
    u=list(u)
    L=s.Matrix(u).jacobian((c,d));tr=s.trace(L);out=s.zeros(3)
    out[0,0]=-tr/3;out[1:,1:]=L-s.eye(2)*tr/3
    out[1:,0]=s.Matrix(u)-L*s.Matrix([c,d])
    return out

def pair(x):
    return (x[2]+a*x[0]+b*x[4]+a*a*x[6]+a*b*x[7],
            x[3]+b*x[1]+a*x[5]+a*b*x[6]+b*b*x[7])

def xi(kk=k):
    return biv(s.Matrix([c/2+2*kk*a,a*c+3*d/2+kk*b]),
               s.Matrix([2*a*c+d+6*kk*b,b*c+2*a*d]),c*c/2-4*kk*d)

def point(kk=1):
    P=xi(kk)
    return {(i,j):{tuple(e):q for e,q in s.Poly(P[i,j],*coords).terms() if q}
            for i,j in itertools.combinations(range(4),2)}

def push(P,forward,inverse,scale=1):
    J=s.Matrix(forward).jacobian(coords)
    return (scale*J*P*J.T).subs(inverse,simultaneous=True)

def component_checks(show=False):
    P=xi();zero(base.jacobi(P));engine.coordinates(point(k))
    assert s.expand(pf(P)-s.Rational(3,2)*(a*c+d+2*k*b)**2)==0
    U,V=lift(P[0,2:4]),lift(P[1,2:4])
    ell=s.Matrix([[1,0,0]]);m=s.Matrix([[2*k*b,a,1]])
    PP=s.Matrix([1,-4*k*a,4*k*a*a-2*k*b])*ell
    zero(PP*PP-PP);assert s.trace(PP)==1
    zero(f*PP.diff(a)+V*PP-PP*V);zero(f*PP.diff(b)-U*PP+PP*U)
    for row,weight in ((ell,s.Rational(2,3)),(m,-s.Rational(5,6))):
        zero(row*V-f*row.diff(a)-weight*f.diff(a)*row)
        zero(row*U+f*row.diff(b)+weight*f.diff(b)*row)
    M=s.Matrix([[b,a],[a,1]]);centre=s.Matrix([-4*k*a,4*k*a*a-2*k*b])
    for w,wanted in ((a,s.Matrix(P[1,2:4]).T/f),(b,-s.Matrix(P[0,2:4]).T/f)):
        Gamma=M.inv()*M.diff(w)-s.Rational(3,2)*s.eye(2)*s.diff(f,w)/f
        zero(Gamma*(s.Matrix([c,d])-centre)-centre.diff(w)-wanted)
    kk,lam=s.symbols('kk lam',nonzero=True)
    zero(push(xi(kk),[a,b,c/kk,d/kk],{a:a,b:b,c:kk*c,d:kk*d})-xi(1))
    zero(push(xi(1),[lam*a,lam*lam*b,lam*c,lam*lam*d],
              {a:a/lam,b:b/(lam*lam),c:c/lam,d:d/(lam*lam)})-lam*xi(1))
    zero(push(xi(1),[c/4,d/2,4*a,2*b],
              {a:c/4,b:d/2,c:4*a,d:2*b})+xi(1))
    shift,other=s.symbols('shift other')
    flow=[a+shift,b+2*shift*a+shift*shift,c-4*shift,d-shift*c+2*shift*shift]
    inverse={a:a-shift,b:b-2*shift*a+shift*shift,c:c+4*shift,d:d+shift*c+2*shift*shift}
    zero(push(xi(1),flow,inverse)-xi(1))
    # A polynomial affine coordinate change identifies the compactification's
    # standard chart with a four-dimensional solvable Lie--Poisson space.
    AA,FF,TT,HH=s.symbols('AA FF TT HH')
    adapted=s.Matrix([a,b-a*a,c+4*a,a*c+d+2*b])
    JA=adapted.jacobian(coords)
    back={a:AA,b:FF+AA*AA,c:TT-4*AA,d:HH-AA*TT+2*AA*AA-2*FF}
    assert JA.det()==1
    zero(adapted.subs(back,simultaneous=True)-s.Matrix([AA,FF,TT,HH]))
    linear=s.Matrix([[0,FF,TT/2,3*HH/2],[-FF,0,HH,0],
                     [-TT/2,-HH,0,0],[-3*HH/2,0,0,0]])
    zero((JA*xi(1)*JA.T).subs(back,simultaneous=True)-linear)
    assert s.expand(pf(linear)-3*HH*HH/2)==0
    assert base.gb(list(linear),[AA,FF,TT,HH])==base.gb([FF,TT,HH],[AA,FF,TT,HH])
    assert s.cancel(FF*s.diff(FF/TT**2,FF)+TT*s.diff(FF/TT**2,TT)/2)==0
    print('X: polynomial Lie--Poisson normal form, exact zero ideal and rank-two first integral PASS')
    translations=[a+shift,b+2*shift*a+shift*shift,c+other,d+other*c/4+other*other/8]
    inverse={a:a-shift,b:b-2*shift*a+shift*shift,c:c-other,d:d-other*c/4+other*other/8}
    transformed=push(xi(1),translations,inverse)
    assert s.expand(transformed[0,2]-c/2-2*a+other/2+2*shift)==0

    x0,x1,x2,y0,y1,y2=s.symbols('x0 x1 x2 y0 y1 y2')
    homogeneous=s.cancel(x0**3*y0**3*pf(P).subs({a:x1/x0,b:x2/x0,c:y1/y0,d:y2/y0},simultaneous=True))
    assert s.expand(homogeneous-s.Rational(3,2)*x0*y0*(x1*y1+x0*y2+2*k*x2*y0)**2)==0
    p=point();co=engine.coordinates(p);assert not engine.jacobi(p)
    J=integer_matrix(engine.derivative_matrix(p))
    D=integer_matrix(engine.parameter_matrix(p,[p]))
    assert engine.annihilates(J,D)
    jc=engine.rank_certificate(J);dc=engine.rank_certificate(D)
    assert (jc[0],dc[0],jc[3],dc[3])==(69,15,33,80)
    mixed=integer_matrix([co[10+8*i:18+8*i]for i in range(8)])
    mc=engine.rank_certificate(mixed)
    assert mc[0]==6 and s.Matrix(mixed).rank()==6
    orbit=engine.rank_certificate(integer_matrix(engine.parameter_matrix(p,[])))
    assert orbit[0]==15
    Z=engine.vector_sum([(1,engine.VX[2]),(2,engine.VX[5]),
                         (-4,engine.VY[2]),(-1,engine.VY[5])])
    assert not engine.lie_derivative(Z,p)
    print('X: Jacobi, Pfaffian, rational block gauge, row equations, quadratic projector, scaling, swap and full additive stabilizer PASS')
    print('X: exact JD=0; ranks J=69, orbit=15; minors mod101 =',jc[3],dc[3],'; mixed rank =',mc[0])
    if show:
        print('Jacobi minor rows:',jc[1]);print('Jacobi minor columns:',jc[2])
        print('Orbit minor rows:',dc[1]);print('Orbit minor columns:',dc[2])
    return mc[0]


def affine_checks():
    x=s.symbols('x0:8');y=s.symbols('y0:8');h0,h1,h2=s.symbols('h0 h1 h2')
    ux,vx=pair(x);uy,vy=pair(y);zz=s.Matrix([c,d])
    blocks={
      'D':(s.Matrix([[-r-1,0],[a,-r]]),s.Matrix([[-(2*r+1)*a,1],[b,-(2*r+1)*a]]),-(r+1)*c*c),
      'W':(s.diag(-r,-r-1),s.Matrix([[-2*r*a,0],[1,-2*(r+1)*a]]),s.Integer(0))}
    rows=[0,1,2,3,4,6,7,8,9,10,11,12,14,15]
    columns={'D':[0,1,2,3,4,5,6,7,8,10,11,12,14,15],
             'W':[0,1,2,3,4,5,6,7,8,9,10,12,14,15]}
    determinants={'D':-64*r*r*(r-1)**4*(r+1)**4*(2*r-1)*(2*r+1)*(2*r+3),
                  'W':-8*r**3*(r-1)**4*(2*r+1)**3*(2*r+3)**3}
    for name,(U,V,B2)in blocks.items():
        assert s.expand(U.det()-r*(r+1))==0
        pu=s.Matrix([ux,uy]);pv=s.Matrix([vx,vy])
        equations=base.coeffs(f*(pu.diff(a)+pv.diff(b))-f.diff(a)*pu-f.diff(b)*pv+V*pu-U*pv)
        M=s.linear_eq_to_matrix(equations,x+y)[0]
        assert s.factor(M.extract(rows,columns[name]).det())==determinants[name]
        # The two constant-centre directions span the kernel wherever this minor is nonzero.
        h=s.Matrix(s.symbols('centre0:2'))
        const_equations=base.coeffs(list(pu+U*h)+list(pv+V*h))
        const_solution=next(iter(s.linsolve(const_equations,x+y)))
        zero(M*s.Matrix(const_solution))
        assert s.Matrix(const_solution).jacobian(h).rank()==2
        if name=='D':
            assert M.subs(r,s.Rational(1,2)).rank()==14
        for rr in (-s.Rational(1,2),-s.Rational(3,2)):
            P=biv(U.subs(r,rr)*zz+pu,V.subs(r,rr)*zz+pv,B2.subs(r,rr)+h0+h1*c+h2*d)
            J=base.jacobi(P);sol=next(iter(s.linsolve(base.coeffs(J[:2],coords),x+y)))
            sub=dict(zip(x+y,sol));free=sorted(set().union(*(q.free_symbols for q in sol)),key=str)
            equations=base.coeffs([q.subs(sub,simultaneous=True)for q in J[2:]],coords)
            if (name,rr)==('D',-s.Rational(1,2)):
                relations=[h1+y[1],h2];finish={y[1]:-h1,h2:0}
                inverse={c:c+h1,d:d-2*y[2]}
                normal=biv([-c/2,a*c+d/2],[d,b*c],-c*c/2+h0+h1*h1/2)
            elif name=='D':
                relations=[h1-y[1],h2+4*y[4],2*h0-y[1]**2+4*y[4]*y[5]]
                finish={h1:y[1],h2:-4*y[4],h0:(y[1]**2-4*y[4]*y[5])/2}
                inverse={c:c-y[1],d:d-y[5]/2};normal=xi(y[4])
            elif rr==-s.Rational(1,2):
                relations=[y[1],h2+y[2]-y[5]/2,h1]
                finish={y[1]:0,y[2]:-h2+y[5]/2,h1:0}
                inverse={c:c-y[3],d:d+y[5]-2*h2}
                normal=biv([c/2+a*h2,-d/2],[a*c+2*b*h2,-a*d+c+2*a*h2],
                           h2*d+h0+h2*y[5]-2*h2*h2)
            else:
                relations=[h1-3*y[1]/2,h0-3*y[1]*y[3]/2,y[6],h2]
                finish={h1:3*y[1]/2,h0:3*y[1]*y[3]/2,y[6]:0,h2:0}
                inverse={c:c-y[3],d:d-y[5]}
                normal=biv([3*c/2,(d+a*y[1])/2],[3*a*c,a*d+c+b*y[1]],3*y[1]*c/2)
            assert base.gb(equations,free+[h0,h1,h2])==base.gb(relations,free+[h0,h1,h2])
            solved=P.subs(sub,simultaneous=True).subs(finish,simultaneous=True).subs(inverse,simultaneous=True)
            zero(solved-normal);zero(base.jacobi(normal))
            print(name,rr,': all 16 coefficients, residual ideal and constant translations PASS')
    print('All half-integer affine exponents exhausted by explicit 14-minors and the exceptional systems PASS')
    # W at -1/2 agrees with the previously classified concurrent family, including its double-line boundary.
    q,H=s.symbols('q H')
    W=biv([c/2+a*q,-d/2],[a*c+2*b*q,-a*d+c+2*a*q],q*d+H)
    oldW=biv([(c+2*a*q)/2,-d/2],[a*c+2*b*q,-a*d-2*c-4*a*q],q*d-2*H)
    zero(push(W,[a,b,c,-2*d],{a:a,b:b,c:c,d:-d/2})-oldW)
    assert s.expand(pf(W)+(c+2*a*q)**2/2-H*f)==0
    W3=biv([3*c/2,(d+a*q)/2],[3*a*c,a*d+c+b*q],3*q*c/2)
    assert s.expand(pf(W3)+3*c*c/2)==0
    qq=s.symbols('qq',nonzero=True)
    target_chart=biv([3*c/2,d/2+a],[3*a*c,a*d+2*b+2*c/qq],3*c)
    zero(push(W3.subs(q,qq),[a,b,c,2*d/qq],{a:a,b:b,c:c,d:qq*d/2})-target_chart)
    print('W exceptional families: exact identifications with existing B_y/Y_x families PASS')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    args=parser.parse_args()
    component_checks(args.certificates);affine_checks()
    print('PASS: the new component and all constant-simple-row cases. Both rows linear remains open.')
