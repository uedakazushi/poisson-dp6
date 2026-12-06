"""Exact plane-cubic stabilizers and radial resonance kernels (Python/SymPy).

The proof in the manuscript uses the pointwise-rank-one lemma before reducing
Poisson structures to these kernels. This script proves all linear kernel
strata and the polynomial stabilizer deformations; it does not replace that
geometric reduction. No external data are required.
"""
from itertools import combinations
import sympy as s

c,d,lam,alpha,beta,gamma,e=s.symbols('c d lam alpha beta gamma e')
W=[s.Matrix(v) for v in [(c,0),(0,d),(1,0),(0,1),(d,0),(0,c),
                         (c*c,c*d),(c*d,d*d)]]
E=[s.eye(8)[:,i] for i in range(8)]
def field(v):return sum((z*k for z,k in zip(W,v)),s.zeros(2,1))
def action(v,f):
    return s.expand(v[0]*s.diff(f,c)+v[1]*s.diff(f,d)
                    -f*(s.diff(v[0],c)+s.diff(v[1],d)))
def wedge(v,w):return s.expand(v[0]*w[1]-v[1]*w[0])
def matrix(polys):
    ds=[s.Poly(s.expand(p),c,d).as_dict() for p in polys]
    mon=sorted(set().union(*(set(p) for p in ds)))
    return s.Matrix([[p.get(m,0) for p in ds] for m in mon]),mon

def operator(f,h):return matrix([action(v,f)+wedge(h,v) for v in W])[0]
def minor(M):
    _,cols=M.rref();_,rows=M[:,list(cols)].T.rref()
    return len(cols),s.factor(M.extract(rows,cols).det())
def kernel_vectors(M,vecs):
    K=s.Matrix.hstack(*vecs)
    assert (M*K).applyfunc(s.expand)==s.zeros(M.rows,len(vecs))
    assert K.rank()==len(vecs)

def fixed_kernel(name,M,vecs):
    kernel_vectors(M,vecs)
    assert M.rank()+len(vecs)==8
    print(name,'kernel dimension',len(vecs))


def main():
    zero=s.zeros(2,1)
    fs=c*(2*d-c*c);ft=d*(2*d-c*c)
    hs=-W[0]-2*W[1];ht=W[4]-W[6]
    models=[('nodal',d*d-c*c*(c+1),[]),('cuspidal',d*d-c**3,[]),
            ('conic secant',fs,[-E[0]-2*E[1]]),
            ('conic tangent',ft,[E[4]-E[6]]),
            ('concurrent',c*d*(c-d),[E[6],E[7]]),
            ('double line',c*c*d,[E[1],E[6],E[7]]),
            ('triple line',s.Integer(1),[E[0]-E[1],E[2],E[3],E[4],E[5]])]
    for name,f,vecs in models:
        M=operator(f,zero)
        if vecs:kernel_vectors(M,vecs)
        assert M.rank()==8-len(vecs)
        print(name,'Poisson-vector-field dimension',len(vecs))

    for name,f,h,hvec,specials,expected,extra in [
        ('secant',fs,hs,-E[0]-2*E[1],
         {2:[-E[0]-2*E[1],E[3],E[6],E[5],E[7]],
          -1:[-E[0]-2*E[1],E[2]+E[5],E[4]-E[6]]},
         8*lam*(lam-2)**4*(lam+1)**2,0),
        ('tangent',ft,ht,E[4]-E[6],
         {2:[2*E[0]+E[1],E[2],E[4],E[6],E[7]],
          -1:[E[0]+2*E[1],E[2]+E[5],E[4]-E[6]]},
         -(lam-2)**4*(lam+1)**2*(lam+4),-4)]:
        M=operator(f,lam*h);kernel_vectors(M,[hvec]);r,q=minor(M)
        assert r==7 and s.expand(q-expected)==0
        assert M.subs(lam,extra).rank()==7
        for value,vecs in specials.items():fixed_kernel(name+' resonance '+str(value),M.subs(lam,value),vecs)
        print(name,'only resonance values -1 and 2; generic kernel dimension 1')

    # Concurrent lines: the degree-three and degree-two blocks are independent.
    f=c*d*(c-d);h=alpha*W[6]+beta*W[7]
    M,mon=matrix([action(v,f)+wedge(h,v) for v in W])
    ML=M.extract([i for i,m in enumerate(mon) if sum(m)==3],[0,1,4,5])
    MT=M.extract([i for i,m in enumerate(mon) if sum(m)==2],[2,3])
    assert s.factor(ML.det())==(alpha+1)*(beta+1)*(alpha+beta-1)
    mins=[s.factor(MT.extract(rows,[0,1]).det()) for rows in combinations(range(3),2)]
    assert all(s.expand(a-b)==0 for a,b in zip(mins,[-(beta-2)*(beta+1),-(alpha+1)*(beta+1),-(alpha-2)*(alpha+1)]))
    # The minors vanish simultaneously exactly at the three pairwise
    # intersections of the displayed resonance lines.
    for A,B in [(-1,-1),(-1,2),(2,-1)]:assert M.subs({alpha:A,beta:B}).rank()==3
    for sub,gcd in [({beta:-1},(alpha-2)*(alpha+1)),
                    ({alpha:-1},(beta-2)*(beta+1)),
                    ({beta:1-alpha},(alpha-2)*(alpha+1))]:
        mm=M.subs(sub);assert mm.rank()==5
        block=ML.subs(sub)
        mins3=[block.extract(rows,cols).det()
               for rows in combinations(range(4),3)
               for cols in combinations(range(4),3)]
        assert s.expand(s.gcd_list(mins3)-gcd)==0
    kernel_vectors(M,[E[6],E[7]])
    print('concurrent kernel dimensions 2 / 3 / 5, off lines / on one line / at intersections')

    # Double line c^2 d. If alpha!=0, the preserving unipotent group removes
    # gamma, so the following strata exhaust all h in its 3-dimensional g_B.
    f=c*c*d
    M=operator(f,alpha*W[1]+beta*W[6])
    kernel_vectors(M,[alpha*E[1]+beta*E[6]])
    assert minor(M)==(7,-alpha**4*beta*(beta+1)**2)
    assert minor(M.subs(beta,0))==(7,alpha**5)
    fixed_kernel('double alpha!=0,beta=-1',M.subs(beta,-1),[E[3],E[5],alpha*E[1]-E[6]])
    assert minor(M.subs(beta,-1))==(5,alpha**4)
    M=operator(f,beta*W[6]+gamma*W[7])
    kernel_vectors(M,[E[6],E[7]])
    assert minor(M)==(6,gamma**4*(beta+1))
    fixed_kernel('double alpha=0,gamma!=0,beta=-1',M.subs(beta,-1),
                 [E[6],E[7],E[5]-gamma*(E[0]+E[1])])
    assert minor(M.subs(beta,-1))==(5,gamma**4)
    M=M.subs(gamma,0)
    kernel_vectors(M,[E[6],E[7],beta*E[0]+(beta-1)*E[1]])
    assert minor(M)==(5,-(beta-2)**2*(beta-1)*(beta+1)**2)
    assert M.subs(beta,1).rank()==5
    fixed_kernel('double pure nilpotent beta=-1',M.subs(beta,-1),
                 [E[6],E[7],E[0]+2*E[1],E[3],E[5]])
    fixed_kernel('double pure nilpotent beta=2',M.subs(beta,2),
                 [E[6],E[7],2*E[0]+E[1],E[2],E[4]])

    # Triple line: affine symplectic conjugacy reduces h to these forms.
    M=operator(s.Integer(1),alpha*(W[0]-W[1]));kernel_vectors(M,[E[0]-E[1]])
    assert minor(M)==(7,4*alpha**6)
    M=operator(s.Integer(1),W[4]+beta*W[3]);kernel_vectors(M,[E[4]+beta*E[3]])
    assert minor(M)==(7,beta**2)
    fixed_kernel('triple nonzero linear nilpotent',M.subs(beta,0),[E[2],E[4]])
    fixed_kernel('triple translation',operator(s.Integer(1),W[2]),[E[2],E[4],E[0]+E[3]])
    print('triple-line kernel strata verified universally')

    # Polynomial preserving deformations used with constant-kernel lifting.
    deformations=[((d+e*c)*(2*d-c*c),ht-e*(W[0]+2*W[1])),
                  (c*d*(c-d+e),alpha*(W[6]+e*W[0])+beta*(W[7]-e*W[1])),
                  (c*d*(c+e),alpha*W[1]+beta*(W[6]+e*W[0])),
                  (c*d*(c-e*d),beta*W[6]+gamma*W[7]),
                  (c*d*(c+e),e*W[1]+beta*(W[6]+e*W[0])),
                  ((1+e*d)**2,(1+e*d)*W[2]),
                  (1+e*c*d,e*(-W[0]+W[1]))]
    for f,h in deformations:assert action(h,s.expand(f))==0
    # Check the stated tangent-to-secant projective change as an actual
    # affine pushforward, including the bivector Jacobian factor.
    G=s.Matrix([[1,-1/e,1/(2*e**2)],[0,1,-1/e],[0,0,1]])
    assert G.det()==1
    z=G.inv()*s.Matrix([1,c,d]);C=z[1]/z[0];D=z[2]/z[0]
    J=s.Matrix([[s.diff(C,c),s.diff(C,d)],[s.diff(D,c),s.diff(D,d)]])
    f,h=deformations[0]
    assert s.factor(f*J.det()-e*C*(2*D-C**2))==0
    assert s.factor((J*h)[0]+e*C)==0
    assert s.factor((J*h)[1]+2*e*D)==0
    # The last two deformations have constant dimensions 3 and 5 near e=0.
    M=operator((1+e*d)**2,(1+e*d)*W[2]);assert M.rank()==5 and M.subs(e,0).rank()==5
    M=operator(1+e*c*d,e*(-W[0]+W[1]));assert M.rank()==3 and M.subs(e,0).rank()==3
    print('all preserving deformations and remaining constant-kernel dimensions verified')


if __name__=='__main__':main()
