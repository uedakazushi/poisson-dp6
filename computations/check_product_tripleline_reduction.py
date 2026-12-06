#!/usr/bin/env python3
"""Exact finite calculations for the triple-line highest-coefficient reduction."""
import json
import sympy as s

c, d = s.symbols('c d')
z = s.symbols('z0:8')
T = s.Matrix([[z[0], z[1], z[2]],
              [z[3], z[4], z[5]],
              [z[6], z[7], -z[0]-z[4]]])
C, D = s.zeros(3), s.zeros(3)
C[1, 0] = 1
D[1, 2] = 1
equations = list(T*C-C*T) + list(T*D-D*T)
matrix, rhs = s.linear_eq_to_matrix(equations, z)
ker = matrix.nullspace()
assert len(ker) == 2
expected = [s.Matrix([0, 0, 0, 1, 0, 0, 0, 0]),
            s.Matrix([0, 0, 0, 0, 0, 1, 0, 0])]
assert ker == expected

def field(M):
    w = M*s.Matrix([1, c, d])
    return s.Matrix([w[1]-c*w[0], w[2]-d*w[0]])

assert field(C) == s.Matrix([1, 0])
assert field(D) == s.Matrix([d, 0])
p, q, r, h, t, u = s.symbols('p q r h t u')
eliminant = s.Poly(r+h*d-d*(t+u*d+d*(p+q*d)), d)
sol = s.solve(eliminant.all_coeffs(), (r, q, t, u), dict=True)
assert sol == [{q: 0, r: 0, t: h, u: -p}]

A0, B0, C0, D0, E0, F0, alpha, beta, gamma = s.symbols(
    'A0 B0 C0 D0 E0 F0 alpha beta gamma')
vx = s.Matrix([A0+B0*c+C0*d, alpha+beta*c+gamma*d])
vy = s.Matrix([D0+E0*c+F0*d+beta*c*c+gamma*c*d,
               alpha*d+beta*c*d+gamma*d*d])

def lie(x, y):
    return (y.jacobian([c, d])*x-x.jacobian([c, d])*y).applyfunc(s.expand)

linear_flat = lie(vx, s.Matrix([d, 0])) + lie(s.Matrix([1, 0]), vy)
assert s.expand(linear_flat[0]-(alpha+E0+3*beta*c+(2*gamma-B0)*d)) == 0
assert linear_flat[1] == 0
constant_flat = lie(vx, vy).subs({beta:0, E0:-alpha, B0:2*gamma})
assert s.expand(constant_flat[1]-(alpha+gamma*d)**2) == 0

print(json.dumps({
    'common_centralizer_basis': ['E10', 'E12'],
    'field_C': [1, 0],
    'field_D': ['d', 0],
    'degree_two_elimination': {'r': 0, 'q': 0, 't': 's', 'u': '-p'},
    'zero_highest_linear_flat_first_component': 'alpha+E0+3*beta*c+(2*gamma-B0)*d',
    'zero_highest_constant_flat_second_component': '(alpha+gamma*d)^2',
    'result': 'all exact checks passed'
}, indent=2))
