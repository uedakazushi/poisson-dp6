"""Complete constant-point extension systems for integral horizontal residuals.

2026-12-07 / v0.28. Python 3 + SymPy and the existing product engines.
All sixteen quadratic-radial mixed coefficients and all four pure cubic
coefficients are retained; the five Jacobi systems are linear over QQ.
"""
import itertools
import sympy as s
import check_product_triangle_four_components as triangle
import check_product_borel_secant_components as borel

a,b,c,d=s.symbols('a b c d');coords=(a,b,c,d);z=s.Matrix([c,d])
source=[(a,0),(0,b),(1,0),(0,1),(b,0),(0,a),(a*a,a*b),(a*b,b*b)]
xx=s.symbols('x0:16');yy=s.symbols('y0:4');variables=(*xx,*yy)
ur=s.Matrix([[sum(xx[2*i+j]*source[i][0]for i in range(8))for j in range(2)]])
vr=s.Matrix([[sum(xx[2*i+j]*source[i][1]for i in range(8))for j in range(2)]])
B3=yy[0]*c**3+yy[1]*c*c*d+yy[2]*c*d*d+yy[3]*d**3
pairs=tuple(itertools.combinations(range(4),2))


def matrix(f,u,v,B):
    pi=s.zeros(4)
    for (i,j),q in zip(pairs,(f,u[0],u[1],v[0],v[1],B)):
        pi[i,j]=s.expand(q);pi[j,i]=-pi[i,j]
    return pi


def jacobi(pi):
    return [s.expand(sum(pi[i,l]*s.diff(pi[j,k],coords[l])+
                         pi[j,l]*s.diff(pi[k,i],coords[l])+
                         pi[k,l]*s.diff(pi[i,j],coords[l])for l in range(4)))
            for i,j,k in itertools.combinations(range(4),3)]


def zero(expr):
    assert all(s.cancel(q)==0 for q in expr)


def solve_extension(name,f,u0,v0,B2,expected):
    pi=matrix(f,u0-(ur*z)[0]*z,v0-(vr*z)[0]*z,B2+B3)
    equations=[co for q in jacobi(pi)for co in s.Poly(q,*coords).coeffs()]
    assert max(s.Poly(q,*variables).total_degree()for q in equations)==1
    solution=next(iter(s.linsolve(equations,variables)))
    sub=dict(zip(variables,solution))
    free=set().union(*(q.free_symbols for q in solution))
    out=(ur.subs(sub,simultaneous=True),vr.subs(sub,simultaneous=True),
         s.expand(B3.subs(sub,simultaneous=True)))
    for got,want in zip(out,expected):
        zero(list(got-want)if isinstance(got,s.MatrixBase)else[got-want])
    expected_free=set().union(*(q.free_symbols for row in expected[:2]for q in row),expected[2].free_symbols)-set(coords)
    assert free==expected_free
    linear,_=s.linear_eq_to_matrix(equations,variables)
    assert linear.rank()==20-len(free)
    solved=pi.subs(sub,simultaneous=True)
    zero(jacobi(solved))
    print(name+': all 20 coefficients, exact linear rank '+str(20-len(free))+', affine solution dimension '+str(len(free))+': PASS')
    return solved


# Degree-two case: no homogeneous binary coefficient of a preserved cubic
# survives the highest-y0-power equation, irrespective of the upper block.
for source_name in ('secant','tangent'):
    for degree in range(4):
        bs=s.symbols('b0:'+str(degree+1))
        Bn=sum(q*c**i*d**(degree-i)for i,q in enumerate(bs))
        equation=(b*(Bn-c*s.diff(Bn,c))+d*s.diff(Bn,c)if source_name=='secant'
                  else Bn-(-a*c+d)*s.diff(Bn,d))
        sol=s.linsolve(s.Poly(s.expand(equation),a,b,c,d).coeffs(),bs)
        assert sol==s.FiniteSet(tuple(0 for _ in bs))
print('Degree-two adjugate connection: all four highest-power binary kernels vanish: PASS')


f=a*b-1
Dsec=solve_extension('secant D',f,s.Matrix([2*a*c+d,a*d]),s.Matrix([-b*c,-c-2*b*d]),-c*d,
    (s.Matrix([[2*a*yy[1]+xx[4],a*yy[2]+yy[1]]]),
     s.Matrix([[-b*yy[1]-yy[2],-2*b*yy[2]+xx[7]]]),yy[1]*c*c*d+yy[2]*c*d*d))
Dtan=solve_extension('tangent D',b-a*a,s.Matrix([c,a*c+2*d]),s.Matrix([3*a*c+d,b*c+3*a*d]),c*c,
    (s.Matrix([[-a*yy[1]+xx[7],-2*yy[1]]]),
     s.Matrix([[-3*a*yy[0]-b*yy[1]+xx[6],-3*a*yy[1]+xx[7]]]),yy[0]*c**3+yy[1]*c*c*d))
W1=solve_extension('secant W1',f,s.Matrix([2*a*c,a*d]),s.Matrix([-2*b*c,-b*d+c]),-2*c*d,
    (s.Matrix([[a*yy[1]+xx[9],a*yy[2]/2+b*xx[9]]]),
     s.Matrix([[-b*yy[1]+yy[2]/2,-b*yy[2]/2+yy[3]]]),yy[1]*c*c*d+yy[2]*c*d*d+yy[3]*d**3))
W2=solve_extension('secant W2',f,s.Matrix([2*a*c,a*d]),s.Matrix([-2*b*c,-b*d+2*a*c]),-4*c*d,
    (s.Matrix([[a*yy[1]/2,a*yy[2]/4]]),
     s.Matrix([[a*yy[2]/2-b*yy[1]/2,a*yy[3]-b*yy[2]/4]]),yy[1]*c*c*d+yy[2]*c*d*d+yy[3]*d**3))
Wtan=solve_extension('tangent W',b-a*a,s.Matrix([2*c,d]),s.Matrix([4*a*c,2*a*d+c]),0,
    (s.Matrix([[xx[10]/2,xx[11]/2-3*yy[3]/2]]),
     s.Matrix([[a*xx[10]+xx[11]/2-3*yy[3]/2,a*xx[11]+xx[7]]]),yy[3]*d**3))
pf=lambda pi:pi[0,1]*pi[2,3]-pi[0,2]*pi[1,3]+pi[0,3]*pi[1,2]
assert s.expand(pf(W2)-(a*a*c+f*d)*(yy[1]*c*c+yy[2]*c*d+yy[3]*d*d-4*c))==0
print('Every W2 extension has a reducible horizontal residual: PASS')


def engine_matrix(pi):
    out=s.zeros(4)
    for (i,j),poly in pi.items():
        out[i,j]=sum(co*s.prod(q**e for q,e in zip(coords,ex))for ex,co in poly.items())
        out[j,i]=-out[i,j]
    return out


def push(pi,new,inverse):
    J=s.Matrix(new).jacobian(coords)
    return (J*pi*J.T).applyfunc(lambda q:s.cancel(q.subs(dict(zip(coords,inverse)),simultaneous=True)))


Vpoint=push(engine_matrix(triangle.family(1)),(a,b,1/d,-c/d),(a,b,-d/c,1/c))
zero(Vpoint-Dsec.subs({xx[4]:2,xx[7]:-1,yy[1]:0,yy[2]:0}))
Bpoint=push(engine_matrix(borel.family(1)),(a,b,-c/d,1/d),(a,b,-c/d,1/d))
zero(Bpoint-W1.subs({xx[9]:1,yy[1]:0,yy[2]:0,yy[3]:1}))
print('All six coefficients: D family contains a conjugate of nu_1 in V_x; W1 family contains a conjugate of beta_1 in B_x: PASS')


# Universal base deformations. For nonzero parameter they are the known
# secant D/W1 bases. The full extension ranks at zero and in those bases
# are both 16; the constant-rank kernel argument is stated in the proof.
eps=s.symbols('eps')
ft=b+eps*b*b-a*a
Du=s.Matrix([(1+3*eps*b)*c+eps*a*d,a*c+(2+3*eps*b)*d])
Dv=s.Matrix([3*a*c+(1+eps*b)*d,b*c+3*a*d])
zero(jacobi(matrix(ft,Du,Dv,c*c-eps*d*d)))
ft=b+eps*eps*b*b-a*a
Wu=s.Matrix([(2+4*eps*eps*b)*c,(1+2*eps*eps*b)*d-eps*c])
Wv=s.Matrix([4*a*c,2*a*d+c])
zero(jacobi(matrix(ft,Wu,Wv,-4*eps*c*d)))
print('Both complete polynomial base deformations satisfy all Jacobi coefficients: PASS')
print('PASS: degree-two pure term uniqueness and the complete constant-point degree-four extensions.')
