"""Exact classification of rank-six Gaussian tensors with abelian kernel.

Python 3 and SymPy, over QQ.  Indices of the global basis f are zero-based.
The assertion that every Poisson tensor has abelian kernel is NOT assumed
or proved by this program.  The four tested supports are representatives
of abelian two-planes in sl(3), with the second radical type obtained by
matrix transposition.
"""
from itertools import combinations
import sympy as S

a, b, c = S.symbols('a b c')
xyz = (a, b, c)
f = [b, a*c, c, S.Integer(1), -a*b-a*a*c, a, -b*b-a*b*c, b*c]
inds = [(2,2),(1,1),(1,0),(2,0),(0,1),(2,1),(0,2),(1,2)]

def unit(i, j):
    m = S.zeros(3); m[i,j] = 1
    return m

F = [unit(*ij)-S.trace(unit(*ij))*S.eye(3)/3 for ij in inds]

def coords(m):
    m = m-m[0,0]*S.eye(3)
    return S.Matrix([m[i,j] for i,j in inds])

def grad(t):
    return S.Matrix([S.diff(t,v) for v in xyz])

def curl(v):
    return S.Matrix([S.diff(v[2],b)-S.diff(v[1],c),
                     S.diff(v[0],c)-S.diff(v[2],a),
                     S.diff(v[1],a)-S.diff(v[0],b)])

def gauss(s, t):
    return s*grad(t)-t*grad(s)

def pfaff(m):
    n = m.rows
    if not n:
        return S.Integer(1)
    return S.expand(sum((-1)**(j+1)*m[0,j]*pfaff(m.extract(
        [i for i in range(1,n) if i!=j],
        [i for i in range(1,n) if i!=j])) for j in range(1,n)))

z = S.symbols('z:15')
pairs = list(combinations(range(6),2))
Z = S.zeros(6)
for t,(i,j) in zip(z,pairs):
    Z[i,j] = t; Z[j,i] = -t
pf = pfaff(Z)

def restricted(kernel):
    es = S.Matrix([[S.trace(k*e) for e in F] for k in kernel]).nullspace()
    e = S.Matrix.hstack(*es)
    h = [sum(f[i]*v[i] for i in range(8)) for v in es]
    w = sum((t*gauss(h[i],h[j]) for t,(i,j) in zip(z,pairs)),S.zeros(3,1))
    eq = S.Poly(S.expand(w.dot(curl(w))),*xyz).coeffs()
    eq = list(dict.fromkeys(S.Poly(q,*z,domain=S.QQ).monic().as_expr()
                            for q in eq if q))
    return e,w,eq

for name,kernel in [
    ('Cartan',[S.diag(1,-1,0),S.diag(0,1,-1)]),
    ('mixed Jordan',[S.diag(1,1,-2),unit(0,1)])]:
    _,_,eq = restricted(kernel)
    gb = S.groebner(eq,*z,order='grevlex',domain=S.QQ)
    assert gb.reduce(pf)[1] == 0
    print(name+': Pfaffian belongs to the Jacobi ideal')

# Kernel span(E01,E02); transposition treats span(E10,E20).
e,w,eq = restricted([unit(0,1),unit(0,2)])
assert e == S.eye(8)[:,[0,1,4,5,6,7]]
gb = S.groebner(eq,*z,order='grevlex',domain=S.QQ)
vanishing = [3,4,5,6,9,14]
for i in vanishing:
    assert gb.reduce(S.expand(pf*z[i]))[1] == 0
for linear in [z[0]+z[13],z[1]+z[12],z[7]-z[11]]:
    assert gb.reduce(S.expand(pf*linear))[1] == 0
sub = {z[i]:0 for i in vanishing}
vs = [t for t in z if t not in sub]
eq_reduced = [S.expand(q.subs(sub)) for q in eq]
pf_reduced = S.expand(pf.subs(sub))
inv = S.symbols('inv')
localized = S.groebner(eq_reduced+[inv*pf_reduced-1],inv,*vs,
                      order='lex',domain=S.QQ)
expected = S.groebner([z[0]+z[13],z[1]+z[12],z[7]-z[11],
                       inv*pf_reduced-1],inv,*vs,order='lex',domain=S.QQ)
assert list(localized) == list(expected)
sub.update({z[0]:-z[13],z[1]:-z[12],z[7]:z[11]})
y0,y1,y2 = -b-a*c,c,1
q = (z[10]*y0**2+z[8]*y1**2-z[2]*y2**2
     +2*z[11]*y0*y1+2*z[12]*y0*y2+2*z[13]*y1*y2)
alpha = S.Matrix([-b,a,0])
assert (w.subs(sub)-q*alpha).applyfunc(S.expand) == S.zeros(3,1)
Q = S.Matrix([[z[10],z[11],z[12]],
              [z[11],z[8],z[13]],[z[12],z[13],-z[2]]])
assert S.expand(pf.subs(sub)+Q.det()) == 0
print('radical: rank-six locus is the nondegenerate-conic open in A^6')

# The fifth canonical kernel is span(E10,E20).  Transposition is an
# involution and exchanges the two radical types, preserving integrability.
e_dual,_,_ = restricted([unit(1,0),unit(2,0)])
transpose = S.Matrix.hstack(*(coords(m.T) for m in F))
C = (e_dual.T*e_dual).inv()*e_dual.T*transpose*e
assert transpose*e == e_dual*C and C.det()!=0
dual_z = S.simplify(C*Z.subs(sub)*C.T)
h_dual = [sum(f[i]*col[i] for i in range(8)) for col in e_dual.columnspace()]
w_dual = sum((dual_z[i,j]*gauss(h_dual[i],h_dual[j]) for i,j in pairs),
             S.zeros(3,1))
assert S.expand(w_dual.dot(curl(w_dual))) == 0
print('dual radical: obtained by the involution M -> M^t')

# Kernel span(N,N^2), N=E01+E12.
e,w,eq = restricted([unit(0,1)+unit(1,2),unit(0,2)])
B = S.eye(8)
assert e == S.Matrix.hstack(B[:,0],B[:,1],B[:,4],B[:,5]-B[:,2],B[:,6],B[:,7])
gb = S.groebner(eq,*z,order='grevlex',domain=S.QQ)
p = z[12]*(z[12]*z[8]-z[13]*z[7]+z[14]*z[6])
assert gb.reduce(S.expand(pf-3*p))[1] == 0
# Pf != 0 implies z12 != 0; scale to z12=1, then localize at p.
norm = {z[12]:1}
vs = [t for t in z if t!=z[12]]
localized = S.groebner([q.subs(norm) for q in eq]+[inv*p.subs(norm)-1],
                      inv,*vs,order='lex',domain=S.QQ)
expected = [inv+S.Rational(1,3),z[0],z[1]+3,z[2],z[3]-2*z[11]/3,
            z[4]+3,z[5],z[6],z[7]-z[11]/3,z[8]+3,z[9],
            z[10]+2*z[11]**2/9+z[14],z[13]]
expected = S.groebner(expected,inv,*vs,order='lex',domain=S.QQ)
assert list(localized) == list(expected)
u,v = S.symbols('u v')
param = dict.fromkeys(z,S.Integer(0))
param.update({z[1]:-3,z[3]:2*u,z[4]:-3,z[7]:u,z[8]:-3,
              z[10]:-2*u*u-v,z[11]:3*u,z[12]:1,z[14]:v})
assert all(S.expand(q.subs(param))==0 for q in eq)
assert pf.subs(param) == -9

# Every normalized solution is a normalizer translate of u=v=0.
s,r = S.symbols('s r')
g = S.eye(3)+s*unit(0,1)+r*unit(0,2)
left_inverse = (e.T*e).inv()*e.T
D = S.Matrix.hstack(*(left_inverse*coords(g*sum(
    (col[i]*F[i] for i in range(8)),S.zeros(3))*g.inv()) for col in e.columnspace()))
M0 = Z.subs(param).subs({u:0,v:0})
assert (D*M0*D.T-Z.subs(param).subs({u:-s,v:-4*r})).applyfunc(S.expand) == S.zeros(6)
print('regular nilpotent: A^2 x Gm, a single normalizer orbit')
