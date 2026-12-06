"""Independent universal linearized Jacobi check; arbitrary functions (SymPy)."""
"""Universal extra tangent direction: exact identity for arbitrary functions."""
import sympy as S
from itertools import combinations
u,v,s,t=S.symbols('u v s t');x=(u,v,s,t)
f=S.Function('f')(v)
A=S.Matrix([S.Function('a')(s,t),S.Function('b')(s,t)])
B=S.Matrix([S.Function('c')(s,t),S.Function('d')(s,t)])
C=B.jacobian([s,t])*A-A.jacobian([s,t])*B
Y=v*A+B
alpha=f-v*S.diff(f,v)/3;beta=-S.diff(f,v)/3
Z=alpha*A+beta*B
F=f*S.diff(f,v,2)/2-S.diff(f,v)**2/3
P=S.zeros(4);E=S.zeros(4)
def setpair(M,i,j,val):M[i,j]=val;M[j,i]=-val
setpair(P,0,1,f)
for i in range(2):setpair(P,0,i+2,-Y[i])
setpair(E,0,1,u*F)
for i in range(2):
 setpair(E,0,i+2,u*(S.diff(Z[i],v)/2-C[i]))
 setpair(E,1,i+2,Z[i])
setpair(E,2,3,S.det(S.Matrix.hstack(A,B)))
for i,j,k in combinations(range(4),3):
 linear=sum(P[i,l]*S.diff(E[j,k],x[l])+E[i,l]*S.diff(P[j,k],x[l])
            +P[j,l]*S.diff(E[k,i],x[l])+E[j,l]*S.diff(P[k,i],x[l])
            +P[k,l]*S.diff(E[i,j],x[l])+E[k,l]*S.diff(P[i,j],x[l]) for l in range(4))
 result=S.simplify(S.expand(linear))
 assert result == 0, ((i,j,k),result)
 print((i,j,k),result,flush=True)
print('Universal Schouten identity verified for arbitrary q,A,B.')
