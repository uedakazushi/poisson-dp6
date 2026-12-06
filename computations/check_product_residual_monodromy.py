"""Exact coefficient checks for residual cubic monodromy and local smooth-cubic exclusion.

2026-12-06 / v0.21. Independent symbolic computation, using SymPy.
"""
import sympy as s

x, y, z = s.symbols("x y z")
Y = s.Matrix([x,y,z])
mons = [x**i*y**j*z**(3-i-j) for i in range(4) for j in range(4-i)]

def deriv(M,F):
    return s.expand(sum(v*s.diff(F,w) for v,w in zip(M*Y,Y)))

def coeffs(F):
    return s.Matrix([s.Poly(s.expand(F),x,y,z).coeff_monomial(m) for m in mons])

def kernel_basis(M, parity=None):
    D=s.Matrix.hstack(*[coeffs(deriv(M,m)) for m in mons])
    if parity is not None:
        P=s.Matrix.hstack(*[coeffs(m.subs(z,-z)-parity*m) for m in mons])
        D=D.col_join(P)
    return [s.expand(sum(c*m for c,m in zip(v,mons))) for v in D.nullspace()]

N2=s.Matrix([[0,1,0],[0,0,0],[0,0,0]])
N3=s.Matrix([[0,1,0],[0,0,1],[0,0,0]])

expected = {
    "J2+1": [z**3,y*z**2,y**2*z,y**3],
    "J3": [z**3,z*(2*x*z-y**2)],
    "J2-1": [z**3,y**2*z],
    "order2": [z**3,x**2*z,x*y*z,y**2*z],
}
actual = {
    "J2+1": kernel_basis(N2),
    "J3": kernel_basis(N3),
    "J2-1": kernel_basis(N2,parity=-1),
    "order2": kernel_basis(s.zeros(3),parity=-1),
}
for name,values in actual.items():
    A=s.Matrix.hstack(*[coeffs(F) for F in values])
    E=s.Matrix.hstack(*[coeffs(F) for F in expected[name]])
    assert A.rank()==E.rank()==A.row_join(E).rank()
    print(name, "invariants:", values)

k10,k20,k21,q0,q1=s.symbols("k10 k20 k21 q0 q1")
cases=[
    ((0,0,1),s.Matrix([[0,0,0],[0,0,0],[q0,q1,0]]),0),
    ((0,1,1),s.Matrix([[0,0,0],[k10,0,0],[k20,0,0]]),x**2*(k20*y-k10*z)),
    ((0,1,2),s.Matrix([[0,0,0],[k10,0,0],[0,k21,0]]),k21*x*y**2-2*k10*x**2*z),
    ((0,1,3),s.Matrix([[0,0,0],[k10,0,0],[0,0,0]]),-3*k10*x**2*z),
]
for exps,Q,want in cases:
    P=s.diag(*exps)
    beta=s.expand(s.Matrix.hstack(Y,P*Y,Q*Y).det())
    assert s.expand(beta-want)==0
    print("Smith",exps,"beta(P,Q0)=",beta)

# A finite symbolic verification of the weight constraints used in the proof.
# Necessity is proven analytically: p=0 -> q=1; p>=1 -> p=1, q<=3.
# For each permitted nontrivial pair, print every cubic monomial with weight m-1.
for p,q in [(0,1),(1,1),(1,2),(1,3)]:
    level=p+q-1
    lowest=[m for m in mons if s.Poly(m,x,y,z).monoms()[0][1]*p+s.Poly(m,x,y,z).monoms()[0][2]*q==level]
    print("residue monomials",(0,p,q),lowest)
print("All exact checks passed.")
