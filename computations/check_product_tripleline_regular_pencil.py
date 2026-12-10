"""Full triple-line Jacobi equations and square-zero highest-pencil reduction.

2026-12-10 / v0.65. Exact rational identities; no rank-two assumption.
The four regular-pencil exclusions use coefficient identities and, for the
nontriangular pencil, an explicit Bezout identity. No Groebner basis is used.
"""
import sympy as s
import check_product as sparse
import check_product_triangle_pure_reduction as tri
import check_product_triangle_regular_triangular as tr

base=tri.base
a,b,c,d=base.coords
E, comm, zero=base.E, tri.comm, tri.zero
N,T=E(0,1)+E(1,2),E(0,2)

def curvature(matrices):
    M,H,P,Q,R,S,K,L=matrices
    return {
      (0,0):comm(P,Q)-M-H,
      (1,0):comm(M,Q)+comm(P,S)-3*K,
      (0,1):comm(R,Q)+comm(P,H)-3*L,
      (2,0):comm(M,S)+comm(K,Q),
      (1,1):comm(M,H)+comm(R,S)+comm(P,K)+comm(L,Q),
      (0,2):comm(R,H)+comm(P,L),
      (3,0):comm(K,S),
      (2,1):comm(K,H)+comm(L,S)+comm(M,K),
      (1,2):comm(M,L)+comm(R,K)+comm(L,H),
      (0,3):comm(R,L)}

def full_identity():
    cc=curvature(base.matrices)
    F=comm(base.U,base.V)-base.U.diff(a)-base.V.diff(b)
    zero(F-sum((a**i*b**j*m for (i,j),m in cc.items()),s.zeros(3)))
    pi=base.bivector(base.U,base.V);pi[0,1]=1;pi[1,0]=-1
    jj=base.jacobi(pi);gamma=tr.cubics(base.matrices,base.B)
    zero(s.Matrix(jj[:2])+tri.field(F))
    zero([jj[2]-sum(base.source[k][0]*gamma[k] for k in range(8)),
          jj[3]-sum(base.source[k][1]*gamma[k] for k in range(8))])
    # Actual source GL2 transformation, compensated to keep pure A=1.
    u,v,w,z,k,l=s.symbols('u v w z k l');g=s.Matrix([[u,v],[w,z]])
    xx=s.Matrix([a,b]);old=g.inv()*xx;det=g.det()
    pushed=g*(old*(old[0]*k+old[1]*l))/det
    transformed=(s.Matrix([[k,l]])*g.inv()/det)*xx
    zero((pushed-xx*transformed[0]).applyfunc(s.cancel))
    print('Full 64+10 Jacobi identity and actual ordered GL2 normalization: PASS',flush=True)

def normal_family(case):
    x,y,k,v,z,w,m,h,r,u,j,alpha,beta=s.symbols('x y k v z w m h r u j alpha beta')
    if case=='one':
        x2,x3=s.symbols('x2 x3')
        M=s.Matrix([[-v-x3,-y-2*w+m,-z],[2*x+3*x2,v+2*x3,m],[0,-x2,-x3]])
        H=M+j*T;R=r*N;S=u*T;K,L=N,s.zeros(3)
        B=x*d+y*d*d+k*d**3+v*c*d+z*c*d*d+x2*c*c+w*c*c*d+x3*c**3
        pars=(x,y,k,v,z,w,m,x2,x3,j,r,u)
    elif case=='chain':
        M=s.Matrix([[-v,-2*w,m],[2*x,v,y],[0,0,0]])
        H=s.Matrix([[-v,-2*w,-z],[2*x,v,y],[0,0,0]])
        R=r*T;S=s.zeros(3);K,L=E(0,1),E(1,2)
        B=x*d+y*d*d+k*d**3+v*c*d+z*c*d*d+w*c*c*d
        pars=(x,y,k,v,z,w,m,r)
    elif case=='commuting':
        M=s.Matrix([[-v,-y-2*w+m,-z],[2*x,v,m],[0,0,0]])
        H=s.Matrix([[-v,-2*w,h],[2*x,v,y],[0,0,0]])
        R=r*N;S=u*T;K,L=N,T
        B=x*d+y*d*d+k*d**3+v*c*d+z*c*d*d+w*c*c*d
        pars=(x,y,k,v,z,w,m,h,r,u)
    else:
        assert case=='exotic'
        M=s.Matrix([[-h-z,y,0],[3*x,2*h+z,3*y],[0,-x,-h]])
        H=s.Matrix([[-h,y,0],[3*x,2*h+z,3*y],[0,-x,-h-z]])
        R=z*E(2,0);S=z*T;K,L=N,E(1,0)-E(2,1)
        B=c*c*(x+y*d+h*c);pars=(x,y,h,z)
    return (M,H,R,S,K,L,B),pars,(alpha,beta)

def high_linear_certificate(case,show=False):
    family,pars,(alpha,beta)=normal_family(case)
    MM,HH,RR,SS,K,L,B=family
    # These two parameters are actual affine source translations.
    MM=MM+2*alpha*K+beta*L;HH=HH+alpha*K+2*beta*L
    RR=RR+alpha*L;SS=SS+beta*K
    matrices=[];variables=[]
    for tag in ('m','h','r','s'):
        matrix,vs=tr.general_matrix(tag);matrices.append(matrix);variables.extend(vs)
    M,H,R,S=matrices;variables.extend(base.bs)
    mat=[M,H,s.zeros(3),s.zeros(3),R,S,K,L]
    cc=curvature(mat);gamma=tr.cubics(mat,base.B)
    equations=[q for ij in ((3,0),(2,1),(1,2),(0,3)) for q in cc[ij]]
    equations+=tr.ob.coefficients([gamma[6],gamma[7]])
    A,rhs=s.linear_eq_to_matrix(equations,variables)
    assert rhs==s.zeros(rhs.rows,1)
    entries=lambda X:[X[0,0],X[0,1],X[0,2],X[1,0],X[1,1],X[1,2],X[2,0],X[2,1]]
    sol=s.Matrix(sum((entries(X) for X in (MM,HH,RR,SS)),[])
          +[s.Poly(B,c,d).coeff_monomial(mon) for mon in base.monomials])
    zero(A*sol)
    D=sol.jacobian((*pars,alpha,beta));assert not any(x.free_symbols for x in D)
    dimension={'one':14,'chain':10,'commuting':12,'exotic':6}[case]
    assert D.rank()==dimension and A.rank()==42-dimension
    if show:
        cert=sparse.rank_certificate([[int(x) for x in row] for row in A.tolist()])
        print(case,'linear certificate',cert,'exact determinant',A.extract(cert[1],cert[2]).det(),flush=True)
    print(case+': complete 42-variable highest linear system, kernel dimension '+str(dimension)+': PASS',flush=True)

def triangular_contradictions():
    # One-dimensional regular pencil. Gamma6 forces M20=0:
    M,ms=tr.general_matrix('m');B=base.B
    gam=tr.ob.lie(N,B)+tr.ob.wedge(M,N)
    co=lambda q,i,j:s.Poly(s.expand(q),c,d).coeff_monomial(c**i*d**j)
    assert s.expand(co(gam,2,0)-2*co(gam,0,1)-3*M[2,0])==0
    for case in ('one','chain','commuting'):
        family,pars,_=normal_family(case);M,H,R,S,K,L,B=family
        P,p=tr.general_matrix('p');Q,q=tr.general_matrix('q')
        cc=curvature([M,H,P,Q,R,S,K,L]);gamma=tr.cubics([M,H,P,Q,R,S,K,L],B)
        if case=='one':
            zero([cc[2,0][1,0]-Q[2,0],cc[2,0][0,0]-Q[1,0],
                  cc[2,0][2,2]+Q[2,1],cc[1,1][2,1]-P[2,0],
                  cc[1,1][0,0]+P[1,0],cc[1,1][2,2]-P[2,1]])
        elif case=='chain':
            zero([cc[2,0][0,0]-Q[1,0],cc[2,0][2,1]+Q[2,0],
                  cc[2,0][0,1]-Q[1,1]+Q[0,0],
                  cc[0,2][1,0]+P[2,0],cc[0,2][1,1]+P[2,1],
                  cc[1,1][2,2]+Q[2,1],cc[1,1][0,0]+P[1,0]])
        else:
            x,y,k,v,z,w,m,h,r,u=pars
            zero([cc[2,0][1,0]-Q[2,0],cc[2,0][0,0]-Q[1,0],
                  cc[2,0][2,2]+Q[2,1],cc[1,1][2,1]-P[2,0],
                  cc[1,1][2,2]-P[2,1]+Q[2,0],
                  cc[0,2][0,1]-2*r*v+P[2,1],
                  co(gamma[4],0,2)-r*v+P[1,0]])
        # Thus P,Q are upper triangular. Constant flatness forces the
        # common diagonal/lower part of M,H to vanish. In all cases the
        # (a^2,01) entry then sets Q11=Q00, and (a,01) becomes -3.
        lower={P[1,0]:0,P[2,0]:0,P[2,1]:0,Q[1,0]:0,Q[2,0]:0,Q[2,1]:0}
        cc0={ij:F.subs(lower,simultaneous=True) for ij,F in cc.items()}
        equations=[cc0[0,0][i,j] for i in range(3) for j in range(i+1)]
        active=sorted(set().union(*(e.free_symbols for e in equations)),key=str)
        values=next(iter(s.linsolve(equations,active)));rule=dict(zip(active,values))
        relation=s.expand(cc0[2,0][0,1].subs(rule,simultaneous=True))
        assert relation==Q[1,1]-Q[0,0]
        final=s.expand(cc0[1,0][0,1].subs(rule,simultaneous=True).subs(Q[1,1],Q[0,0]))
        assert final==-3
        print(case+': upper-triangular P,Q and final curvature coefficient -3: PASS',flush=True)

def exotic_contradiction():
    family,pars,_=normal_family('exotic');M,H,R,S,K,L,B=family
    x,y,h,z=pars;t=s.symbols('t')
    P,p=tr.general_matrix('p');Q,q=tr.general_matrix('q')
    cc=curvature([M,H,P,Q,R,S,K,L])
    equations=[e for ij in ((2,0),(1,1),(0,2)) for e in cc[ij]]
    A,rhs=s.linear_eq_to_matrix(equations,(*p,*q))
    assert A.rank()==15
    PP=s.Matrix([[-7*y*z/3,0,0],[-t,2*y*z/3,0],[4*x*z,t-z*z,5*y*z/3]])
    QQ=s.Matrix([[5*x*z/3,t-z*z,4*y*z],[0,2*x*z/3,t],[0,0,-7*x*z/3]])
    entries=lambda X:[X[0,0],X[0,1],X[0,2],X[1,0],X[1,1],X[1,2],X[2,0],X[2,1]]
    solution=s.Matrix(entries(PP)+entries(QQ));zero(A*solution-rhs)
    assert solution.diff(t).rank()==1
    cc=curvature([M,H,PP,QQ,R,S,K,L])
    assert s.expand(cc[0,0][0,0]-(2*h+t*t-t*z*z-16*x*y*z*z+z))==0
    hvalue=8*x*y*z*z-t*t/2+t*z*z/2-z/2
    mm=[v.subs(h,hvalue) for v in (M,H,PP,QQ,R,S,K,L)]
    gamma=tr.cubics(mm,B.subs(h,hvalue))
    co=lambda q,i,j:s.Poly(s.expand(q),c,d).coeff_monomial(c**i*d**j)
    assert co(gamma[0],1,0)==6*x*x and co(gamma[0],1,2)==6*y*y
    # Closed-point implication: x^2=y^2=0 implies x=y=0 over C.
    final=curvature(mm)
    f=t*(t-z*z)**2-z*(t-z*z)-2
    g=t*t*(t-z*z)+t*z+2
    assert s.expand(final[1,0][0,1].subs({x:0,y:0})-s.Rational(3,2)*f)==0
    assert s.expand(final[0,1][1,0].subs({x:0,y:0})+s.Rational(3,2)*g)==0
    assert s.expand((t*z-2)*f+(-t*z+z**3+2)*g)==8
    print('Exotic pencil: exact square equations and Bezout constant 8: PASS',flush=True)

def main(show=False):
    full_identity()
    for case in ('one','chain','commuting','exotic'):high_linear_certificate(case,show)
    triangular_contradictions();exotic_contradiction()
    print('All regular highest pencils excluded; four square-zero inputs remain: PASS',flush=True)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
