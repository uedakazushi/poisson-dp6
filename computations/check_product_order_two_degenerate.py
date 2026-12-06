"""Order-two triangle projector identities and two non-Lie support components.

2026-12-07 / v0.25. Python 3 + SymPy and current project helpers.
Finite exact identities complement the geometric proof in the paper.
"""
import itertools
import sympy as s
import check_product as p
from check_product_translation_components import swap


def point(t=1):
    a,b,c,d = [p.variable(i) for i in range(4)]
    one = p.mon(p.ZERO)
    f = p.add(p.mul(a,b),one,-1)
    H = p.vector_sum([(1,p.VX[0]),(-1,p.VX[1])])
    E = p.vector_sum([(1,p.VX[6]),(-2,p.VX[3])])
    K = p.vector_sum([(3,p.VY[0]),(1,p.VY[1])])
    return p.sum_objects([(2,{(0,1):f}),(-3,{(2,3):p.mul(c,d)}),
                          (1,p.wedge(H,K)),(2,p.wedge(p.VX[3],p.VY[5])),
                          (-t,p.wedge(E,p.VY[3]))])


def symbolic_checks():
    a,b,c,d,t = s.symbols('a b c d t')
    coords = (a,b,c,d)
    f = a*b-1
    u = s.Matrix([3*a*c/2,a*d/2-t*a*a/2])
    v = s.Matrix([-3*b*c/2,-b*d/2+c-t*a*b/2+t])
    J = s.zeros(4)
    for (i,j),expr in zip(itertools.combinations(range(4),2),
                          (2*f,2*u[0],2*u[1],2*v[0],2*v[1],-3*c*d)):
        J[i,j],J[j,i] = expr,-expr
    for i,j,k in itertools.combinations(range(4),3):
        jac = sum(J[i,l]*s.diff(J[j,k],coords[l])+
                  J[j,l]*s.diff(J[k,i],coords[l])+
                  J[k,l]*s.diff(J[i,j],coords[l]) for l in range(4))
        assert s.expand(jac) == 0
    pf = s.expand(J[0,1]*J[2,3]-J[0,2]*J[1,3]+J[0,3]*J[1,2])
    assert s.expand(pf-6*c*(t*a*f-f*d-a*c)) == 0
    M = s.Matrix([[1,0],[a,f]])
    center = s.Matrix([0,t*a])
    z = s.Matrix([c,d])-center
    omega = [(M.inv()*M.diff(w)-s.Rational(3,2)*s.eye(2)*s.diff(f,w)/f).applyfunc(s.cancel)
             for w in (a,b)]
    for w,O,wanted in zip((a,b),omega,(v/f,-u/f)):
        assert all(s.cancel(e)==0 for e in O*z-center.diff(w)-wanted)
    residual = -s.Rational(3,2)*(c*(d-t*a)+a*c*c/f)
    assert s.cancel(residual+s.det(s.Matrix.hstack(u,v))/f+s.Rational(3,2)*c*d)==0
    P = s.Matrix([[1,0,0],[0,0,0],[t*a,0,0]])
    assert P*P == P and s.trace(P)==1
    for w,O in zip((a,b),omega):
        C = s.zeros(3);C[1:,1:]=O
        C[1:,0]=-center.diff(w)-O*center
        assert all(s.cancel(e)==0 for e in P.diff(w)+C*P-P*C)
    change = s.Matrix([a,b,c/t,d/t])
    derivative = change.jacobian(coords)
    expected = J.subs(t,1).subs({c:c/t,d:d/t}, simultaneous=True)
    assert all(s.cancel(e)==0 for e in derivative*J*derivative.T-expected)
    x0,x1,x2 = s.symbols('x0 x1 x2')
    C = x1*x2-x0*x0
    assert s.gcd(s.gcd(x1*C,x0*x0*x1),x0*C)==1
    def bracket(X,Y,variables):
        return s.Matrix([s.expand(sum(X[j]*s.diff(Y[i],variables[j])-Y[j]*s.diff(X[i],variables[j])
                                      for j in range(2))) for i in range(2)])
    H=s.Matrix([a,-b]);E=s.Matrix([a*a,a*b-2]);F=s.Matrix([0,1])
    assert bracket(F,E,(a,b))==s.Matrix([0,a])
    K=s.Matrix([3*c,d]);PP=s.Matrix([0,c]);Q=s.Matrix([0,1])
    assert bracket(K,PP,(c,d))==2*PP
    assert bracket(K,Q,(c,d))==-Q
    assert bracket(PP,Q,(c,d))==s.zeros(2,1)
    print('Universal Jacobi, Pfaffian, rational block gauge, projector, scaling and support brackets: PASS')


def triangle_exhaustion_checks():
    a,b,c,d,r = s.symbols('a b c d r')
    u0,u1,v0,v1 = s.symbols('u0 u1 v0 v1')
    hv = (u0,u1,v0,v1)
    f = a*b-1
    center = s.Matrix([u0*a+u1*b,v0*a+v1*b])
    z = s.Matrix([c,d])-center
    # All linear-center extensions: full coefficient ideals, with every r retained.
    for name in ('D','W1','W2'):
        if name == 'D':
            gamma = [s.Matrix([[(r+1)*b,0],[-1,r*b]])/f,
                     s.Matrix([[r*a,-1],[0,(r+1)*a]])/f]
            residual = -r*(a*z[0]+z[1])*(z[0]+b*z[1])/f
            expected = [u1,v0,(r+1)*u0,(r+1)*v1,u0*v1]
        else:
            j = int(name[-1]);g = a**j
            gamma = [s.Matrix([[r*s.diff(f,w),0],[s.diff(g,w),(r+1)*s.diff(f,w)]])/f
                     for w in (a,b)]
            residual = j*r*(z[0]*z[1]+g*z[0]**2/f)
            expected = ([u1,v1,(2*r+1)*u0,(2*r+3)*v0,u0*v0]
                        if j==1 else list(hv))
        U = (-f*(gamma[1]*z-center.diff(b))).applyfunc(s.cancel)
        V = (f*(gamma[0]*z-center.diff(a))).applyfunc(s.cancel)
        equations = []
        for i in range(2):
            equations += [cc for mon,cc in s.Poly(b*U[i]-a*V[i],a,b,c,d).terms()
                          if mon[0]+mon[1]==3]
            for expr in (U[i],V[i]):
                equations += [cc for mon,cc in s.Poly(expr,a,b,c,d).terms()
                              if mon[0]+mon[1]>2]
        B = s.cancel(residual+s.det(s.Matrix.hstack(U,V))/f)
        for w in (a,b):
            equations += s.Poly(s.fraction(s.cancel(s.diff(B,w)))[0],a,b,c,d).coeffs()
        actual = s.groebner(equations,*hv,r)
        wanted = s.groebner(expected,*hv,r)
        assert list(actual)==list(wanted),(name,actual,wanted)
        print(name+': complete linear-center coefficient ideal verified over QQ.')

    # The (1,1) constant-image frame: globality forces k h=0 in both source types.
    lam = s.symbols('lam');k=3*lam-1
    h1,h2=center
    for ff,R2 in [(a*b-1,s.Matrix([[a,1],[1,b]])),
                  (b-a*a,s.Matrix([[a,b],[1,a]]))]:
        N=s.eye(3);N[:2,:2]=R2;N[2,:2]=s.Matrix([[h1,h2]])
        D=s.diag(lam,lam,1-2*lam)
        omega=[(N.inv()*N.diff(w)-N.inv()*D*N*s.diff(ff,w)/ff).applyfunc(s.cancel)
               for w in (a,b)]
        U=(-ff*omega[1]).applyfunc(s.cancel);V=(ff*omega[0]).applyfunc(s.cancel)
        equations=[]
        for expr in b*U-a*V:
            equations += [cc for mon,cc in s.Poly(expr,a,b).terms() if sum(mon)==3]
        assert list(s.groebner(equations,*hv,lam))==list(s.groebner([k*h for h in hv],*hv,lam))
    print('Both linear conic frames: moving constant-image projector forces trivial monodromy.')

    # Generic (0,2) image-frame: verify the complete coefficient formula used in the proof.
    y=s.Matrix(s.symbols('y0:3'));kap,k=s.symbols('kap k')
    gvars=s.symbols('g0:6')
    g=sum(cc*m for cc,m in zip(gvars,(1,a,b,a*a,a*b,b*b)))
    lam=(k+1)/3
    def poisson_from_frame(ff,gg,hh,ll,kk):
        N=s.Matrix([[1,0,0],[gg,ff,0],[hh[0],hh[1],1]])
        D=s.diag(ll,ll,1-2*ll)
        omega=[(N.inv()*N.diff(w)-N.inv()*D*N*s.diff(ff,w)/ff).applyfunc(s.cancel)
               for w in (a,b)]
        U=(-ff*omega[1]).applyfunc(s.cancel);V=(ff*omega[0]).applyfunc(s.cancel)
        residual=kk*y[0]*(gg*y[0]+ff*y[1])*(hh[0]*y[0]+hh[1]*y[1]+y[2])/ff
        B=s.cancel(residual+s.det(s.Matrix.hstack(y,U*y,V*y))/ff)
        return U,V,B
    def bracket(f,g):return s.diff(f,a)*s.diff(g,b)-s.diff(f,b)*s.diff(g,a)
    for ff in (a*b-1,b-a*a):
        U,V,B=poisson_from_frame(ff,g,(h1,h2),lam,kap)
        A=(kap*g-k*bracket(ff,g))/ff
        D0=bracket(ff,h2)+kap*h2
        E0=bracket(ff,h1)+bracket(g,h2)+kap*h1+A*h2
        F0=bracket(g,h1)+A*h1
        expected=kap*y[0]*y[1]*y[2]+A*y[0]**2*y[2]+D0*y[0]*y[1]**2+E0*y[0]**2*y[1]+F0*y[0]**3
        assert s.cancel(B-expected)==0
    print('Generic image-frame pure coefficient conditions verified for both source types.')

    # Surviving nonconstant-image families and the alpha1 symmetry.
    pp,qq=s.symbols('pp qq')
    coords=(a,b,c,d)
    def lie_pi(Z,J):
        return s.Matrix(4,4,lambda i,j:s.expand(sum(Z[l]*s.diff(J[i,j],coords[l])-
                    J[l,j]*s.diff(Z[i],coords[l])-J[i,l]*s.diff(Z[j],coords[l])
                    for l in range(4))))
    for ll,hh,kk in [(s.Rational(1,6),(qq*a,0),1),
                     (s.Rational(1,2),(pp*qq*a,qq*b),-1)]:
        U,V,B=poisson_from_frame(f,pp*a*a,hh,ll,kk)
        assert s.cancel(B-kk*y[0]*y[1]*y[2])==0
        def vf(M):
            v=M*s.Matrix([1,c,d]);return [s.expand(v[1]-c*v[0]),s.expand(v[2]-d*v[0])]
        J=s.zeros(4)
        for (i,j),cc in zip(itertools.combinations(range(4),2),(f,*vf(U),*vf(V),kk*c*d)):
            J[i,j],J[j,i]=cc,-cc
        assert lie_pi(s.Matrix([a,-b,2*c,d]),J)==s.zeros(4)
        for i,j,k0 in itertools.combinations(range(4),3):
            assert s.expand(sum(J[i,l]*s.diff(J[j,k0],coords[l])+J[j,l]*s.diff(J[k0,i],coords[l])+
                                J[k0,l]*s.diff(J[i,j],coords[l]) for l in range(4)))==0
    # The other moving-kernel branch has weights (1,2) on target coordinates.
    vals=(f,(a*c-qq*a*a)/2,-a*d/2,(-b*c-qq*a*b)/2+qq,b*d/2+c-qq*a,-c*d/2)
    J=s.zeros(4)
    for (i,j),cc in zip(itertools.combinations(range(4),2),vals):J[i,j],J[j,i]=cc,-cc
    assert lie_pi(s.Matrix([a,-b,c,2*d]),J)==s.zeros(4)
    print('All surviving image families and the remaining kernel branch have the asserted alpha1 symmetry.')


def main(show=False):
    symbolic_checks()
    triangle_exhaustion_checks()
    chi = point()
    assert not p.jacobi(chi)
    assert p.analyze('Y_x',chi,[chi],expected=16,show=show)==(68,16,52,100)
    co = p.coordinates(chi)
    assert p.rank_certificate([co[10+8*i:18+8*i] for i in range(8)])[0]==3
    assert p.rank_certificate(p.parameter_matrix(chi,[]))[0]==15
    symmetry=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1]),(1,p.VY[1])])
    assert not p.lie_derivative(symmetry,chi)
    reverse=swap(chi)
    assert p.analyze('Y_y',reverse,[reverse],expected=16,show=show)==(68,16,63,13)
    assert p.rank_certificate(p.parameter_matrix(reverse,[]))[0]==15
    a,b,c,d = [p.variable(i) for i in range(4)]
    f=p.add(p.mul(a,b),p.mon(p.ZERO),-1)
    H=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1])])
    K=p.vector_sum([(-3,p.VY[0]),(-1,p.VY[1])])
    twice_w=p.sum_objects([(2,{(0,1):f}),(-3,{(2,3):p.mul(c,d)}),
                           (-1,p.wedge(H,K)),(2,p.wedge(p.VX[3],p.VY[5]))])
    assert point(0)==twice_w
    print('Both exact J D identities and complementary rank certificates; W1 boundary: PASS')


if __name__ == '__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
