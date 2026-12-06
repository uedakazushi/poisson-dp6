"""Exact identities for the high-mixed-rank rank-two reduction.

Place beside check_product.py.  Python 3 and SymPy suffice; no data input.
The bundle argument and the exhaustive reduction are proved in the text.
This script checks the coordinate bracket identity, its global normal form,
and a toric radial boundary family relevant to the remaining low-rank cases.
"""
import sympy as s
import check_product as p


def check_bilinear_bracket():
    a, b, c, d = s.symbols('a b c d')
    coords = (a, b, c, d)
    x, y = s.Matrix([1, a, b]), s.Matrix([1, c, d])
    P = s.Matrix(3, 3, s.symbols('p:9'))
    Q = s.Matrix(3, 3, s.symbols('q:9'))
    py, qx = P*y, Q*x
    alpha, beta = py[0], qx[0]
    U = s.Matrix([py[1]-a*alpha, py[2]-b*alpha, 0, 0])
    V = s.Matrix([0, 0, qx[1]-c*beta, qx[2]-d*beta])
    pqx, qpy = P*Q*x, Q*P*y
    W_x = s.Matrix([pqx[1]-a*pqx[0], pqx[2]-b*pqx[0], 0, 0])
    W_y = s.Matrix([0, 0, qpy[1]-c*qpy[0], qpy[2]-d*qpy[0]])
    bracket = V.jacobian(coords)*U-U.jacobian(coords)*V
    assert all(s.expand(z) == 0 for z in bracket-beta*U+alpha*V+W_x-W_y)
    print('general P,Q bracket: four exact polynomial identities')


def check_standard_standard():
    U = {0: p.add(p.variable(2), p.variable(0), -1),
         1: p.add(p.variable(3), p.variable(1), -1)}
    V = {2: p.add(p.variable(0), p.variable(2), -1),
         3: p.add(p.variable(1), p.variable(3), -1)}
    pi = p.wedge(U, V)
    assert not p.jacobi(pi)
    coeffs = p.coordinates(pi)
    assert coeffs[:10] == [0]*10 and coeffs[74:] == [0]*10
    matrix = s.Matrix([coeffs[10+8*i:18+8*i] for i in range(8)])
    assert matrix.det() == -3
    named = [(2,0,0),(1,0,1),(1,1,0),(2,1,1),(-1,2,6),
             (-1,3,7),(1,4,5),(1,5,4),(-1,6,2),(-1,7,3)]
    normal = p.sum_objects((v,p.wedge(p.VX[i],p.VY[j])) for v,i,j in named)
    assert normal == pi
    print('standard-standard Casimir: global, Jacobi=0, mixed determinant=-3')


def check_toric_radial_kernel():
    c, d, alpha, beta = s.symbols('c d alpha beta')
    fields = [(c,0),(0,d),(1,0),(0,1),(d,0),(0,c),(c*c,c*d),(c*d,d*d)]
    target = [-beta*c*d, alpha*c*d, (1-beta)*d, (alpha+1)*c,
              (1-beta)*d*d, (alpha+1)*c*c,
              (alpha-beta-1)*c*c*d, (alpha-beta-1)*c*d*d]
    for (v,w), expected in zip(fields, target):
        expression = v*d+w*c-c*d*(s.diff(v,c)+s.diff(w,d))+alpha*c*w-beta*d*v
        assert s.expand(expression-expected) == 0
    print('toric radial kernel: beta=1, alpha=-1, alpha-beta=1 resonance lines')


def check_toric_radial_point():
    h=p.vector_sum([(3,p.VY[0]),(1,p.VY[1])])
    z=[h,p.VY[2],p.VY[4]]
    pure={(2,3):p.cubic_polynomial((1,1),2)}
    scale=p.sum_objects([(1,pure),(-1,p.wedge(p.VX[0],h))])
    parameters=[scale]+[p.wedge(p.VX[4],v) for v in z]
    parameters += [p.wedge(p.VX[2],v) for v in z]
    point=p.sum_objects(zip([1,2,5,7,11,13,17],parameters))
    alpha_derivative=p.sum_objects([(-1,p.wedge(p.VX[0],p.VY[0])),
                                   (2,p.wedge(p.VX[4],p.VY[0])),
                                   (11,p.wedge(p.VX[2],p.VY[0]))])
    parameters.append(alpha_derivative)
    result=p.analyze('toric radial boundary subfamily',point,parameters)
    assert result[:2]==(65,16)
    assert s.Matrix(p.derivative_matrix(point)).rank()==65
    assert s.Matrix(p.parameter_matrix(point,parameters)).rank()==16
    print('toric radial point: tangent dimension 19, subfamily rank 16; contained in R_triangle')


if __name__ == '__main__':
    check_bilinear_bracket()
    check_standard_standard()
    check_toric_radial_kernel()
    check_toric_radial_point()
