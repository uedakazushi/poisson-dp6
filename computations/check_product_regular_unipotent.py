"""Exact checks for the complete regular-unipotent conic-line branch.

2026-12-06 / v0.24. Requires SymPy. The Fuchs lattice extension lemma has a
self-contained proof in product_regular_unipotent.tex; these calculations
verify the centralizer, invariant cubic kernel, and universal Poisson family.
"""
import itertools
import sympy as s

y0, y1, y2 = s.symbols('y0 y1 y2')
y = s.Matrix([y0, y1, y2])
N = s.Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
coeff = s.symbols('m:9')
M = s.Matrix(3, 3, coeff)
sol = s.linsolve(list(M*N-N*M)+[s.trace(M)], coeff)
expected = s.FiniteSet((0, coeff[5], coeff[2], 0, 0, coeff[5], 0, 0, 0))
assert sol == expected, sol
print('Centralizer in sl3 is exactly span(N,N^2).')

mons = [y0**i*y1**j*y2**(3-i-j) for i in range(4) for j in range(4-i)]
q = s.symbols('q:10')
F = sum(v*m for v, m in zip(q, mons))
DF = s.expand(y1*s.diff(F,y0)+y2*s.diff(F,y1))
kernel_matrix, _ = s.linear_eq_to_matrix(s.Poly(DF,y0,y1,y2).coeffs(),q)
assert 10-kernel_matrix.rank() == 2
Q = 2*y0*y2-y1*y1
for invariant in (y2*Q, y2**3):
    assert s.expand(y1*s.diff(invariant,y0)+y2*s.diff(invariant,y1)) == 0
print('Invariant cubic kernel is exactly span(y2*(2*y0*y2-y1^2), y2^3).')

t, gamma, delta, eps = s.symbols('t gamma delta eps')
Mt = s.Matrix([[0,1,0],[t,0,1],[0,t,0]])
ell = y2-t*y0
def directional(mat, polynomial):
    return s.expand(sum((mat*y)[i]*s.diff(polynomial,y[i]) for i in range(3)))
assert directional(Mt,ell) == directional(Mt,Q) == 0
assert s.expand(Mt.charpoly().as_expr()-Mt.charpoly().gen*(Mt.charpoly().gen**2-2*t)) == 0
Bt = s.expand(gamma*ell*Q+delta*ell**3)
assert directional(Mt,Bt) == 0
print('Semisimple deformation preserves the line, conic, and cubic universally.')

a,b,c,d = s.symbols('a b c d')
coords = [a,b,c,d]
v = Mt*s.Matrix([1,c,d])
vertical = [s.expand(v[1]-c*v[0]), s.expand(v[2]-d*v[0])]
Baff = Bt.subs({y0:1,y1:c,y2:d},simultaneous=True)
for name,f in [('secant',a*b-1),('tangent-to-secant',b+eps*b*b-a*a)]:
    J = s.zeros(4)
    J[0,1] = f
    J[2,3] = Baff
    for i,h in enumerate([s.diff(f,b),-s.diff(f,a)]):
        for j,w in enumerate(vertical):
            J[i,j+2] = -h*w
    for i,j in itertools.combinations(range(4),2):
        J[j,i] = -J[i,j]
    for i,j,k in itertools.combinations(range(4),3):
        jac = sum(J[i,l]*s.diff(J[j,k],coords[l])
                  +J[j,l]*s.diff(J[k,i],coords[l])
                  +J[k,l]*s.diff(J[i,j],coords[l]) for l in range(4))
        assert s.expand(jac) == 0,(name,i,j,k,s.factor(jac))
    pf = s.expand(J[0,1]*J[2,3]-J[0,2]*J[1,3]+J[0,3]*J[1,2])
    assert s.expand(pf-f*Baff) == 0
    print(name+': full universal Jacobi=0 and Pfaffian=f*B.')

# Generic SNC: the conic gamma*Q+delta*ell^2 is smooth and meets ell=0
# in the distinct roots of 2*t*y0^2-y1^2 when gamma*t != 0.
conic = s.hessian(gamma*Q+delta*ell**2,(y0,y1,y2))/2
assert s.expand(conic.det()-gamma**2*(gamma-2*delta*t)) == 0
assert s.expand((gamma*Q+delta*ell**2).subs(y2,t*y0)-gamma*(2*t*y0*y0-y1*y1)) == 0
print('Generic conic determinant and transverse line intersection checked.')
print('PASS: complete regular-unipotent branch checks.')
