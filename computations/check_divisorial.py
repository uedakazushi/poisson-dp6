"""Symbolic certificates for the divisorial Poisson classification on Fl(3)."""
import sympy as S
a,b,c=S.symbols('a b c')
B=S.Matrix(3,3,S.symbols('B:9'))
x=S.Matrix([1,a,b]); y=S.Matrix([-b-a*c,c,1]);v=B*y
w=S.Matrix([-b*v[0]+v[2],a*v[0]-v[1],0])
curl=S.Matrix([-S.diff(w[1],c),S.diff(w[0],c),S.diff(w[1],a)-S.diff(w[0],b)])
frob=S.expand(w.dot(curl))
q=S.expand((x.T*B.adjugate()*x)[0])
print('Frobenius:',S.factor(frob),flush=True)
print('adjugate:',S.factor(q),flush=True)
print('difference',S.expand(frob-q),'sum',S.expand(frob+q),flush=True)
assert S.expand(frob-q)==0
eq=S.Poly(frob,a,b,c).as_dict()
print('6 coefficient equations:',eq,flush=True)
f=[b,a*c,c,S.Integer(1),-a*b-a*a*c,a,-b*b-a*b*c,b*c]
def grad(g):return S.Matrix([S.diff(g,z) for z in (a,b,c)])
def gauss(g,h):return (g*grad(h)-h*grad(g)).applyfunc(S.expand)
z=S.symbols('z:3')
plus=z[0]*gauss(f[4],f[6])+z[1]*gauss(f[0],f[5])+z[2]*gauss(f[1],f[7])
minus=z[0]*gauss(f[2],f[3])+z[1]*gauss(f[1],f[5])+z[2]*gauss(f[0],f[7])
assert (plus-(z[0]*y[0]**2-z[1]*y[2]**2+z[2]*y[1]**2)*gauss(a,b)).applyfunc(S.expand)==S.zeros(3,1)
assert (minus-(z[0]*x[0]**2+z[1]*x[1]**2-z[2]*x[2]**2)*gauss(c,S.Integer(1))).applyfunc(S.expand)==S.zeros(3,1)
print('Both parabolic T families identified with quadratic times pencil.')
q00,q01,q02,q11,q12,q22=S.symbols('q00 q01 q02 q11 q12 q22')
Q=S.Matrix([[q00,q01,q02],[q01,q11,q12],[q02,q12,q22]])
lhs=sum((Q[i,j]*gauss(a*y[i],b*y[j]) for i in range(3) for j in range(3)),S.zeros(3,1))
rhs=(y.T*Q*y)[0]*gauss(a,b)
assert (lhs-rhs).applyfunc(S.expand)==S.zeros(3,1)
print('General symmetric Q Gaussian identity verified.')
for r in (1,2,3):
 Qr=S.diag(*([1]*r+[0]*(3-r)))
 J=S.zeros(6);J[:3,3:]=Qr;J[3:,:3]=-Qr
 assert J.rank()==2*r
print('Rank examples 2,4,6 verified; general rank proof uses block matrix.')
jac=S.Matrix(list(eq.values())).jacobian(list(B))
assert jac.subs(dict(zip(B,S.diag(1,0,0)))).rank()==3
print('At B=diag(1,0,0), residual Frobenius Jacobian rank is 3.')
