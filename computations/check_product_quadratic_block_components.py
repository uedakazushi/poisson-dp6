"""Four rank-two-mixed components from quadratic triangular block gauges.

2026-12-06 / v0.23. Uses SymPy plus the existing product engine.
The parameter identities are checked coefficient by coefficient over Z;
the final small symbolic checks audit the degree-reduction identities.
"""
import sympy as s
import check_product as p
from check_product_net import pfaffian
from check_product_translation_components import swap, mm, comm


def family_basis(j):
    assert j in (1, 2)
    x, y = p.VX, p.VY
    a, b, c, d = [p.variable(i) for i in range(4)]
    f = p.add(p.mul(a, b), p.mon(p.ZERO), -1)
    hx = p.vector_sum([(1, x[0]), (-1, x[1])])
    ex = x[3] if j == 1 else p.vector_sum([(2, x[5])])
    base = p.sum_objects([
        (1, {(0, 1): f}), (-1, p.wedge(hx, y[1])),
        (1, p.wedge(ex, y[5]))])
    delta = p.sum_objects([
        (j, {(2, 3): p.mul(c, d)}),
        (-1, p.wedge(hx, p.vector_sum([(1, y[0]), (1, y[1])])) )])
    return base, delta


def family(j, r):
    base, delta = family_basis(j)
    return p.sum_objects([(1, base), (r, delta)])


def symbolic_reduction():
    import sympy as s
    u1, u2, v1, v2, e1, e2 = s.symbols('u1 u2 v1 v2 e1 e2')
    N = s.Matrix([u1, u2]) * s.Matrix([[v1, v2]])
    residue = N.adjugate() * s.diag(e1, e2) * N
    expected = (e1-e2)*u1*u2*s.Matrix([
        [v1*v2, v2**2], [-v1**2, -v1*v2]])
    assert (residue-expected).applyfunc(s.expand) == s.zeros(2)
    print('Rank-one row matrix: double-pole coefficient identity verified symbolically.')

    a, b, c, d, r, q = s.symbols('a b c d r q')
    coefficients = s.symbols('p0:6')
    monomials = [s.Integer(1), a, b, a*a, a*b, b*b]
    polynomial = sum(x*m for x, m in zip(coefficients, monomials))
    f = a*b-1
    M = s.Matrix([[1, 0], [polynomial, f]])
    omega_a = M.inv()*M.diff(a) + r*s.diff(f, a)/f*s.eye(2)
    omega_b = M.inv()*M.diff(b) + r*s.diff(f, b)/f*s.eye(2)
    Ua, Va = -f*omega_b, f*omega_a
    assert (Ua-s.Matrix([[-r*a, 0], [-s.diff(polynomial,b), -(r+1)*a]])).applyfunc(s.cancel) == s.zeros(2)
    assert (Va-s.Matrix([[r*b, 0], [s.diff(polynomial,a), (r+1)*b]])).applyfunc(s.cancel) == s.zeros(2)
    z = s.Matrix([c, d])
    beta = s.Matrix.hstack(Ua*z, Va*z).det()
    weight = b*s.diff(polynomial,b)-a*s.diff(polynomial,a)
    assert s.expand(beta-r*weight*c*c) == 0
    residual = q*c*(polynomial*c+f*d)/f
    pure = residual+beta/f
    assert s.cancel(pure-(q*c*d+(q*polynomial+r*weight)*c*c/f)) == 0
    print('Triangular gauge, residual, and q*p+r*(b*p_b-a*p_a)=h*f verified symbolically.')

    square_pure = q*c*c/f + beta/f
    assert s.cancel(square_pure-(q+r*weight)*c*c/f) == 0
    assert s.Poly(weight,a,b).coeff_monomial(a*b) == 0
    assert s.Poly(weight,a,b).coeff_monomial(1) == 0
    A, B, z, y1, y2 = s.symbols('A B z y1 y2')
    assert s.cancel((A*y1+B*z*y2)**2/z
                    -(A*A*y1*y1/z+2*A*B*y1*y2+B*B*z*y2*y2)) == 0
    degrees = [(dd,alpha,beta0) for dd in range(2) for alpha in range(4)
               for beta0 in range(2) if 2*dd+alpha+2*beta0 == 3]
    assert set(degrees) == {(0,1,1), (0,3,0), (1,1,0)}
    print('Square residual: local +/-n valuation expression and all three factor-degree cases verified.')
    print('Square triangular case has q+r*D(p)=h*f; ab/constant coefficients force q=0.')

    weights = [0, -1, 1, -2, 0, 2]
    for monomial, eigenvalue in zip(monomials, weights):
        assert s.expand(b*s.diff(monomial,b)-a*s.diff(monomial,a)-eigenvalue*monomial) == 0
    assert s.expand(s.prod(q+r*w for w in weights)
                    -q*q*(q-r)*(q+r)*(q-2*r)*(q+2*r)) == 0
    print('Degree <=2 weight spaces: only a, b, a^2, b^2 survive for nonzero q.')


def main(show=False):
    a, b, c, d = [p.variable(i) for i in range(4)]
    f = p.add(p.mul(a, b), p.mon(p.ZERO), -1)
    hx = p.vector_sum([(1, p.VX[0]), (-1, p.VX[1])])
    radial = p.vector_sum([(1, p.VY[0]), (1, p.VY[1])])
    expected = {1: (68, 16, 90, 36), 2: (68, 16, 27, 43)}
    for j in (1, 2):
        base, delta = family_basis(j)
        assert not p.jacobi(base)
        assert not p.jacobi(delta)
        assert not p.jacobi_derivative(base, delta)
        assert not pfaffian(base) and not pfaffian(delta)
        aj = a if j == 1 else p.mul(a, a)
        pf = p.mul(c, p.add(p.mul(aj, c), p.mul(f, d)))
        assert pfaffian(family(j, 1)) == {e: j*v for e, v in pf.items()}
        z = p.vector_sum([(1, hx), (-j, p.VY[0])])
        for symmetry in (z, radial):
            assert not p.lie_derivative(symmetry, base)
            assert not p.lie_derivative(symmetry, delta)
        print('j=' + str(j) + ': universal Jacobi/Pfaffian and two independent stabilizers verified.')

        point = family(j, 2)
        assert p.analyze('W_' + str(j) + ',x at r=2', point,
                         [point, delta], expected=16, show=show) == expected[j]
        assert p.rank_certificate(p.parameter_matrix(point, []))[0] == 14
        co = p.coordinates(point)
        mixed = [co[10+8*i:18+8*i] for i in range(8)]
        assert p.rank_certificate(mixed)[0] == 2
        reverse = swap(point)
        result = p.analyze('W_' + str(j) + ',y at r=2', reverse,
                           [reverse, swap(delta)], expected=16, show=show)
        assert p.rank_certificate(p.parameter_matrix(reverse, []))[0] == 14
        print('swap certificate:', result)

    H = [[0,0,0], [0,1,0], [0,0,-1]]
    E1 = [[0,0,0], [0,0,0], [1,0,0]]
    E2 = [[0,0,0], [0,0,0], [0,2,0]]
    zero = [[0]*3 for _ in range(3)]
    for j, E in ((1, E1), (2, E2)):
        assert comm(H, E) == [[-j*v for v in row] for row in E]
        assert mm(E, E) == zero
        assert p.rank_certificate(E)[0] == 1
        assert sum(mm(H,H)[i][i] for i in range(3)) == 2
        assert sum(mm(H,E)[i][i] for i in range(3)) == 0
    print('Both source derived lines are minimal nilpotent.')
    print('Intrinsic trace ratios tr_3(H^2)/tr_support(ad H)^2 are 2 and 1/2.')
    print('All four components: exact J=68, family=16, G orbit=14, mixed rank=2.')
    symbolic_reduction()
    check_jordan_block_exhaustive()
    check_tangent_scalar_block()


def global_row_matrices(r):
    a, b = s.symbols('a b')
    unknowns = s.symbols('h0:8') + s.symbols('e0:8') + s.symbols('g0:8')
    eta = 2*r+1
    traces = [-eta, eta, 0, 0, 0, 0, 0, 0]
    matrices = [s.Matrix([[unknowns[i]+traces[i]/2, unknowns[8+i]],
                           [unknowns[16+i], -unknowns[i]+traces[i]/2]])
                for i in range(8)]
    U = matrices[2]+a*matrices[0]+b*matrices[4]+a*a*matrices[6]+a*b*matrices[7]
    V = matrices[3]+b*matrices[1]+a*matrices[5]+a*b*matrices[6]+b*b*matrices[7]
    return a, b, unknowns, U, V


def row_equations(row, U, V, a, b, r, f=None):
    if f is None:
        f = a*b-1
    expressions = list(row*V-f*row.diff(a)-r*s.diff(f,a)*row)
    expressions += list(row*U+f*row.diff(b)+r*s.diff(f,b)*row)
    return [co for expression in expressions for co in s.Poly(expression,a,b).coeffs()]


def check_linear_rows():
    r = s.symbols('r')
    a, b, unknowns, U, V = global_row_matrices(r)
    f = a*b-1
    for name, row, sign in [
            ('point on C away from L', s.Matrix([[a-1,b-1]]), -1),
            ('point on C intersection L', s.Matrix([[1,b]]), 1)]:
        equations = row_equations(row,U,V,a,b,r)
        A, rhs = s.linear_eq_to_matrix(equations,unknowns)
        assert not (set().union(*(x.free_symbols for x in A)))
        assert A.rank() == 24
        solutions = list(s.linsolve(equations,unknowns))
        assert len(solutions) == 1
        substitution = dict(zip(unknowns,solutions[0]))
        UU = U.subs(substitution).applyfunc(s.expand)
        VV = V.subs(substitution).applyfunc(s.expand)
        expected_u = s.Matrix([[-r*a,sign],[0,-(r+1)*a]])
        expected_v = s.Matrix([[(r+1)*b,0],[-sign,r*b]])
        assert (UU-expected_u).applyfunc(s.expand) == s.zeros(2)
        assert (VV-expected_v).applyfunc(s.expand) == s.zeros(2)
        M = s.Matrix([[a,sign],[sign,b]])
        assert (VV/f-M.inv()*M.diff(a)-r*b/f*s.eye(2)).applyfunc(s.cancel) == s.zeros(2)
        assert (-UU/f-M.inv()*M.diff(b)-r*a/f*s.eye(2)).applyfunc(s.cancel) == s.zeros(2)
        print(name + ': coefficient rank 24; unique scalar-monodromy determinant connection.')

    equations = row_equations(s.Matrix([[1,a-b]]),U,V,a,b,r)
    A, rhs = s.linear_eq_to_matrix(equations,list(unknowns)+[r])
    ra, rab = A.rank(), A.row_join(rhs).rank()
    assert rab == ra+1
    print('point on L away from C: exact ranks',ra,rab,'=> no solution for any r.')


def check_constant_rows():
    a,b,c,d,r,q=s.symbols('a b c d r q')
    f=a*b-1
    x=s.symbols('x0:8')
    U=x[2]+a*x[0]+b*x[4]+a*a*x[6]+a*b*x[7]
    V=x[3]+b*x[1]+a*x[5]+a*b*x[6]+b*b*x[7]
    closed=s.expand(-f*(s.diff(U,a)+s.diff(V,b))+b*U+a*V)
    solutions=list(s.linsolve(s.Poly(closed,a,b).coeffs(),x))
    assert len(solutions)==1
    substitution=dict(zip(x,solutions[0]))
    UU,VV=s.expand(U.subs(substitution)),s.expand(V.subs(substitution))
    coefficient=substitution[x[0]]
    assert s.expand(UU-a*coefficient)==0 and s.expand(VV+b*coefficient)==0
    assert len(set().union(coefficient.free_symbols,UU.free_symbols,VV.free_symbols)-{a,b})==1
    print('Constant square residual: closed global lower form is a multiple of dlog(f).')

    # For residual q*c^2/f, flatness is d(f*gamma)=0.
    assert s.expand(s.diff(U,a)+s.diff(V,b)) == x[0]+x[1]+3*a*x[6]+3*b*x[7]
    substitution={x[1]:-x[0],x[6]:0,x[7]:0}
    pp=x[3]*a-x[2]*b-x[0]*a*b+x[5]*a*a/2-x[4]*b*b/2
    assert s.expand(V.subs(substitution)-s.diff(pp,a))==0
    assert s.expand(-U.subs(substitution)-s.diff(pp,b))==0
    weight=b*s.diff(pp,b)-a*s.diff(pp,a)
    assert s.Poly(q+r*weight,a,b).coeff_monomial(a*b)==0
    assert s.Poly(q+r*weight,a,b).coeff_monomial(1)==q
    print('Residual q*c^2/f: exact quadratic primitive; ab/constant coefficients force q=0.')


def check_normal_form_and_deformation():
    a,b,c,d,r,q,k,epsilon=s.symbols('a b c d r q k epsilon')
    f=a*b-1
    B=q*(c*c-epsilon*d*d)
    # K = r*Euler + k*(c*d_d + epsilon*d*d_c).
    K=s.Matrix([r*c+k*epsilon*d,r*d+k*c])
    biv=s.zeros(4)
    biv[0,1]=f
    biv[2,3]=B
    for j in range(2):
        biv[0,j+2]=-a*K[j]
        biv[1,j+2]=b*K[j]
    biv=biv-biv.T
    coordinates=[a,b,c,d]
    for i,j,l in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]:
        jac=sum(biv[i,m]*s.diff(biv[j,l],coordinates[m])
                +biv[j,m]*s.diff(biv[l,i],coordinates[m])
                +biv[l,m]*s.diff(biv[i,j],coordinates[m]) for m in range(4))
        assert s.expand(jac)==0
    pf=biv[0,1]*biv[2,3]-biv[0,2]*biv[1,3]+biv[0,3]*biv[1,2]
    assert s.expand(pf-f*B)==0
    assert s.expand((K[0]*s.diff(B,c)+K[1]*s.diff(B,d)
                     -(s.diff(K[0],c)+s.diff(K[1],d))*B))==0
    print('Jordan normal form and full epsilon deformation: universal Jacobi and Pfaffian verified.')

    # Independently verify the globality and all pairwise brackets of the limit.
    x,y=p.VX,p.VY
    aa,bb,cc,dd=[p.variable(i) for i in range(4)]
    ff=p.add(p.mul(aa,bb),p.mon(p.ZERO),-1)
    hx=p.vector_sum([(1,x[0]),(-1,x[1])])
    directions=[{(0,1):ff},{(2,3):p.mul(cc,cc)},
                p.wedge(hx,p.vector_sum([(1,y[0]),(1,y[1])])),p.wedge(hx,y[5])]
    from itertools import combinations
    for direction in directions:
        p.coordinates(direction)
        assert not p.jacobi(direction)
    for left,right in combinations(directions,2):
        assert not p.jacobi_derivative(left,right)
    print('All four normal-form directions are global and pairwise compatible over Z.')


def check_jordan_block_exhaustive():
    degrees={(dd,alpha,beta) for dd in range(2) for alpha in range(4)
             for beta in range(2) if 2*dd+alpha+2*beta==3}
    assert degrees=={(0,1,1),(0,3,0),(1,1,0)}
    check_linear_rows()
    check_constant_rows()
    check_normal_form_and_deformation()
    check_tangent_jordan_block()


def check_tangent_jordan_block():
    r = s.symbols('r')
    a,b,unknowns,U,V = global_row_matrices(r)
    eta = 2*r+1
    U = U+eta*(a-1)/2*s.eye(2)
    V = V-eta*(2*a+b)/2*s.eye(2)
    f = b-a*a
    for name,row in [('tangent conic, ordinary point',s.Matrix([[a,b]])),
                     ('tangent conic, tangency point',s.Matrix([[1,a]]))]:
        equations = row_equations(row,U,V,a,b,r,f)
        A,rhs = s.linear_eq_to_matrix(equations,unknowns)
        assert A.rank()==24
        solutions = list(s.linsolve(equations,unknowns))
        assert len(solutions)==1
        substitution = dict(zip(unknowns,solutions[0]))
        UU,VV = U.subs(substitution),V.subs(substitution)
        assert (UU-s.Matrix([[-r,a],[0,-r-1]])).applyfunc(s.expand)==s.zeros(2)
        assert (VV-s.Matrix([[-(2*r+1)*a,b],[1,-(2*r+1)*a]])).applyfunc(s.expand)==s.zeros(2)
        M=s.Matrix([[1,a],[a,b]])
        assert (VV/f-M.inv()*M.diff(a)-r*s.diff(f,a)/f*s.eye(2)).applyfunc(s.cancel)==s.zeros(2)
        assert (-UU/f-M.inv()*M.diff(b)-r*s.diff(f,b)/f*s.eye(2)).applyfunc(s.cancel)==s.zeros(2)
        print(name+': unique degree-one gauge; two-block monodromy is scalar.')
    equations=row_equations(s.Matrix([[1,b]]),U,V,a,b,r,f)
    A,rhs=s.linear_eq_to_matrix(equations,list(unknowns)+[r])
    assert (A.rank(),A.row_join(rhs).rank())==(24,25)
    print('Tangent line away from contact point: exact ranks 24/25, no solution for any r.')

    c,d,q,k,epsilon=s.symbols('c d q k epsilon')
    f=b+epsilon*b*b-a*a
    B=q*(c*c-epsilon*d*d)
    K=s.Matrix([r*c+k*epsilon*d,r*d+k*c])
    biv=s.zeros(4)
    biv[0,1]=f
    biv[2,3]=B
    for j in range(2):
        biv[0,j+2]=-s.diff(f,b)*K[j]
        biv[1,j+2]=s.diff(f,a)*K[j]
    biv=biv-biv.T
    coordinates=[a,b,c,d]
    for i,j,l in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]:
        jac=sum(biv[i,m]*s.diff(biv[j,l],coordinates[m])
                +biv[j,m]*s.diff(biv[l,i],coordinates[m])
                +biv[l,m]*s.diff(biv[i,j],coordinates[m]) for m in range(4))
        assert s.expand(jac)==0
    pf=biv[0,1]*biv[2,3]-biv[0,2]*biv[1,3]+biv[0,3]*biv[1,2]
    assert s.expand(pf-f*B)==0
    print('Tangent Jordan normal form deforms to SNC secant/triangle over Z[r,q,k,epsilon].')


def check_symbolic_bivector(biv, coordinates, expected_pf):
    for i,j,k in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]:
        jac=sum(biv[i,m]*s.diff(biv[j,k],coordinates[m])
                +biv[j,m]*s.diff(biv[k,i],coordinates[m])
                +biv[k,m]*s.diff(biv[i,j],coordinates[m]) for m in range(4))
        assert s.cancel(jac)==0
    pf=biv[0,1]*biv[2,3]-biv[0,2]*biv[1,3]+biv[0,3]*biv[1,2]
    assert s.cancel(pf-expected_pf)==0


def check_tangent_scalar_block():
    a,b,c,d,r,q,epsilon,t=s.symbols('a b c d r q epsilon t')
    z=s.Matrix([c,d])
    M=s.Matrix([[b,a],[a,1+epsilon*b]])
    f=s.expand(M.det())
    U=(-f*(M.inv()*M.diff(b)+r*s.diff(f,b)/f*s.eye(2))).applyfunc(s.cancel)
    V=(f*(M.inv()*M.diff(a)+r*s.diff(f,a)/f*s.eye(2))).applyfunc(s.cancel)
    expected_u=s.Matrix([[-r-1-(2*r+1)*epsilon*b,epsilon*a],
                         [a,-r-(2*r+1)*epsilon*b]])
    expected_v=s.Matrix([[-(2*r+1)*a,1+epsilon*b],
                         [b,-(2*r+1)*a]])
    assert (U-expected_u).applyfunc(s.expand)==s.zeros(2)
    assert (V-expected_v).applyfunc(s.expand)==s.zeros(2)
    beta=s.expand(s.Matrix.hstack(U*z,V*z).det())
    w=M*z
    qs=r*(epsilon*w[0]**2-w[1]**2)
    pure=-(r+1)*(c*c-epsilon*d*d)
    assert s.expand(qs+beta-f*pure)==0

    # At the tangent point, solve all Q and all fixed binary quadratic B.
    unknowns=s.symbols('A0 A1 A2 h0 h1 h2')
    A0,A1,A2,h0,h1,h2=unknowns
    Q=A0*w[0]**2+A1*w[0]*w[1]+A2*w[1]**2
    numerator=s.expand((Q+beta-f*(h0*c*c+h1*c*d+h2*d*d)).subs(epsilon,0))
    equations=s.Poly(numerator,a,b,c,d).coeffs()
    coefficients,rhs=s.linear_eq_to_matrix(equations,unknowns)
    assert coefficients.rank()==6
    assert list(s.linsolve(equations,unknowns))==[(0,0,-r,-r-1,0,0)]
    biv=s.zeros(4)
    biv[0,1]=f
    biv[2,3]=pure
    for j in range(2):
        biv[0,j+2]=(U*z)[j]
        biv[1,j+2]=(V*z)[j]
    biv=biv-biv.T
    check_symbolic_bivector(biv,[a,b,c,d],qs)
    print('Tangent determinant: unique Q=-r*z2^2, B=-(r+1)*c^2; full D_x degeneration verified.')

    # The triangular scalar equation on polynomials of total degree <= 2.
    monomials=[s.Integer(1),a,b,a*a,a*b,b*b]
    def E(polynomial):
        return s.expand(s.diff(polynomial,a)+2*a*s.diff(polynomial,b))
    action=s.Matrix([[s.Poly(E(monomial),a,b).coeff_monomial(other)
                      for monomial in monomials] for other in monomials])
    assert action**5==s.zeros(6)
    assert s.expand((q*s.eye(6)-r*action).det()-q**6)==0
    f=b-a*a
    assert E(f)==0
    parameters=s.symbols('p0:6')
    h=s.symbols('h')
    polynomial=sum(co*monomial for co,monomial in zip(parameters,monomials))
    equations=s.Poly(q-r*E(polynomial)-h*f,a,b).coeffs()
    solution=list(s.linsolve(equations,list(parameters)+[h]))
    assert solution==[(parameters[0],q/r,-parameters[3],parameters[3],0,0,0)]
    print('Tangent triangular equations: q-rE invertible for q!=0; square case p=(q/r)*a+lambda*f+mu, B=0.')

    # Simultaneous deformation of the conic and the horizontal quadratic.
    f=b+t*t*b*b-a*a
    polynomial=q/r*(a+t*b)
    def H(polynomial):
        return s.expand((1+2*t*t*b)*s.diff(polynomial,a)+2*a*s.diff(polynomial,b))
    assert s.expand(q+2*r*t*polynomial-r*H(polynomial))==0
    K=s.Matrix([r*c,(r+1)*d])
    u=-(1+2*t*t*b)*K+s.Matrix([0,-t*q/r*c])
    v=-2*a*K+s.Matrix([0,q/r*c])
    biv=s.zeros(4)
    biv[0,1]=f
    biv[2,3]=2*r*t*c*d
    for j in range(2):
        biv[0,j+2]=u[j]
        biv[1,j+2]=v[j]
    biv=biv-biv.T
    residual_numerator=q*c*c+2*r*t*c*(polynomial*c+f*d)
    check_symbolic_bivector(biv,[a,b,c,d],residual_numerator)

    # Explicit identification with eta_{1,r}, valid for q*r*t != 0.
    new=s.Matrix([1+2*t*(a+t*b),1+2*t*(-a+t*b),c,r*d/(2*q*t)])
    jacobian=new.jacobian([a,b,c,d])
    pushed=jacobian*biv*jacobian.T/(2*t)
    aa,bb,cc,dd=new
    kk=s.Matrix([r*cc,(r+1)*dd])
    eta=s.zeros(4)
    eta[0,1]=aa*bb-1
    eta[2,3]=r*cc*dd
    for j in range(2):
        eta[0,j+2]=-aa*kk[j]
        eta[1,j+2]=bb*kk[j]+(cc if j==1 else 0)
    eta=eta-eta.T
    assert (pushed-eta).applyfunc(s.cancel)==s.zeros(4)
    print('Tangent square triangular branch: full Poisson degeneration and exact eta_{1,r} coordinate identity verified.')



if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--certificates', action='store_true')
    main(parser.parse_args().certificates)
