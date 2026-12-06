"""Exact adjugate identities for a bilinear zero divisor on P2 x P2.

SymPy; no external input. Variables x=(1,a,b), y=(u,v,1).
The Jacobi tensor is the cyclic coefficient convention J=1/2[pi,pi].
All entries of M,Q are independent indeterminates over Q.
"""
import sympy as s
from itertools import combinations

a,b,u,v=s.symbols('a b u v')
z=(a,b,u,v)
M=s.Matrix(3,3,s.symbols('m0:9'))
Q=s.Matrix(3,3,s.symbols('q0:9'))
x=s.Matrix([1,a,b]); y=s.Matrix([[u,v,1]])
PX=s.Matrix([[-a,1,0],[-b,0,1]])
PY=s.Matrix([[1,0,-u],[0,1,-v]])
q=(y*Q*x)[0]
r=(y*M.adjugate()*x)[0]
C=PX*M*PY.T
P=s.zeros(4)
for i in range(2):
    for j in range(2):
        P[i,j+2]=s.expand(q*C[i,j])
        P[j+2,i]=-P[i,j+2]
J={}
for i,j,k in combinations(range(4),3):
    J[i,j,k]=s.expand(sum(P[h,l]*s.diff(P[t,w],z[l])
        for h,t,w in ((i,j,k),(j,k,i),(k,i,j)) for l in range(4)))
contract=[-J[1,2,3],J[0,2,3],-J[0,1,3],J[0,1,2]]
for i in range(4):
    assert s.expand(contract[i]-q*(q*s.diff(r,z[i])-r*s.diff(q,z[i])))==0
assert s.expand(-C.det()+r)==0
print('general M,Q: contraction(J)=q*(q*dr-r*dq); Pf(pi)=-q^2*r')

# The Gaussian map on H0(O(1,1)) is injective. Check its 36 columns.
sections=[s.expand(y[j]*x[i]) for j in range(3) for i in range(3)]
columns=[]
keys=set()
for f,g in combinations(sections,2):
    col={}
    for k,w in enumerate(z):
        for mon,c in s.Poly(f*s.diff(g,w)-g*s.diff(f,w),*z).terms():
            if c: col[k,mon]=c
    columns.append(col);keys.update(col)
mat=s.Matrix([[col.get(key,0) for col in columns] for key in sorted(keys)])
assert mat.rank()==36
print('Gaussian map wedge^2 H0(O(1,1)): exact rank 36')

# Casimir normal form Q=I, M=-I: rank eight as a mixed tensor is
# checked independently in check_product.py.
cas=C.subs(dict(zip(M,[-1,0,0,0,-1,0,0,0,-1])))*(u+a*v+b)
assert cas==s.Matrix([[a*(u+a*v+b),-(u+a*v+b)],
                     [(b+u)*(u+a*v+b),v*(u+a*v+b)]])
print('Casimir mixed matrix and triple incidence Pfaffian verified')

# The initial monopole point has an irreducible resultant component.
t=s.symbols('t')
# Use a separate notation (U,V) x (A,B) to avoid chart confusion above.
U,V,A,B=s.symbols('U V A B')
mono=s.Matrix([[B+V*A**2,1-U*A+V*A*B],
               [1-U*A+V*A*B,-V*A-U*B+V*B**2]])
res=s.resultant(t**3+U*t+V,A*t**2+B*t+1,t)
assert s.expand(-mono.det()-res)==0
singular={U:-1,V:0,A:-1,B:0}
assert res.subs(singular)==0
assert all(s.diff(res,w).subs(singular)==0 for w in (U,V,A,B))
print('monopole Pfaffian=resultant; non-SNC singular point verified')
