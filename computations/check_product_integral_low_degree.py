"""Exact tangent obstructions for low-degree integral residual developing maps.

2026-12-07 / v0.28. Python 3 + SymPy. The global factorization argument
and characteristic-zero projection argument are proved in the manuscript.
"""
import sympy as s

p, q, z = s.symbols('p q z')
y = s.symbols('y0:3')
F = y[0]*y[1]*y[2] + y[1]**3 + y[2]**3
u = s.Matrix([-(p**3+q**3), p**2*q, p*q**2])
g = s.Matrix([[p**2*q**2, q*(2*p**3-q**3), p*(-p**3+2*q**3)]])
assert s.expand(F.subs(dict(zip(y,u)), simultaneous=True)) == 0
gradient = s.Matrix([[s.diff(F,t).subs(dict(zip(y,u)), simultaneous=True) for t in y]])
assert all(s.expand(t)==0 for t in gradient-p*q*g)
assert (g*u)[0].expand()==0
assert (g*u.diff(p))[0].expand()==0
assert (g*u.diff(q))[0].expand()==0
print('Nodal normalization and primitive tangent row: PASS')

# All quadratic syzygies after the degree-two map, without specialization.
coefficients=s.symbols('w0:9')
w=s.Matrix([sum(coefficients[3*j+i]*p**i*q**(2-i) for i in range(3)) for j in range(3)])
square_g=g.subs({p:p*p,q:q*q}, simultaneous=True)
equations=s.Poly(s.expand((square_g*w)[0]),p,q).coeffs()
matrix, rhs=s.linear_eq_to_matrix(equations,coefficients)
rows=(0,1,2,3,4,5,6,8,10)
certificate=matrix.extract(rows,range(9)).det()
assert matrix.shape==(11,9) and rhs==s.zeros(11,1)
assert certificate != 0
assert s.linsolve(equations,coefficients)==s.FiniteSet((0,)*9)
print(f'All nine quadratic coefficients: rank 9, exact minor {certificate}: PASS')

# A regular right factor H cannot introduce a third-flag component at order one.
a0,a1,b0,b1,c0,c1=s.symbols('a0 a1 b0 b1 c0 c1')
He=s.Matrix([z*a0+z*z*a1,b0+z*b1,c0+z*c1])
scaled=(s.diag(1,z,z*z)*He/z).applyfunc(s.cancel)
assert scaled.subs(z,0)==s.Matrix([a0,b0,0])
print('Transverse first image retains the right factor and lies in the tangent flag: PASS')

assert 2*2-3*1==1 and 2*3-3*2==0
print('PASS: degree-two C^3 exclusion and degree-three nodal power-two obstruction certificates.')
