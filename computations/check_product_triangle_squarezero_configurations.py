"""Three two-dimensional square-zero triangle boundary pencils.

2026-12-10 / v0.57. Check actual source permutations, geometric normal-form
coefficient identities, all flat equations, and independent cubic exclusions
for coincident-image and coincident-kernel mixed configurations. The latter
is not inferred by treating negative transpose as a Poisson symmetry.
"""
import sympy as s

import check_product_triangle_regular_nontriangular as regular

base, triangle = regular.base, regular.triangle
a, b, c, d = base.coords
E, zero, comm = regular.E, regular.zero, regular.comm
flat, cubics, matrix = regular.flat, regular.cubics, regular.matrix


def source_boundary_permutations():
    matrices = base.matrices
    A, H, P, Q, R, S, K, L = matrices
    U = a*A+P+b*R+a*a*K+a*b*L
    V = b*H+Q+a*S+a*b*K+b*b*L
    x, y = s.symbols('x y')
    substitution = {a: 1/y, b: x/y}
    up = (-b*U/(a*a)+V/a).subs(substitution, simultaneous=True)
    vp = (-U/(a*a)).subs(substitution, simultaneous=True)
    expected_u = x*(H-A)+S+y*Q-x*x*R-x*y*P
    expected_v = -y*A-K-x*L-x*y*R-y*y*P
    zero((up-expected_u).applyfunc(s.cancel))
    zero((vp-expected_v).applyfunc(s.cancel))
    zero((-V.subs({a:y,b:x}, simultaneous=True)
          -(-x*H-Q-y*S-x*x*L-x*y*K)).applyfunc(s.expand))
    zero((-U.subs({a:y,b:x}, simultaneous=True)
          -(-y*A-P-x*R-x*y*L-y*y*K)).applyfunc(s.expand))
    print('Actual cyclic and transposition source boundary changes: PASS')


def common_space_and_distinct_mixed():
    x, y, z, w, k, l = s.symbols('x y z w k l')
    D = s.diag(s.Rational(2, 3), -s.Rational(1, 3), -s.Rational(1, 3))
    H, A = D+x*E(0,1)+y*E(0,2), -D+z*E(0,1)+w*E(0,2)
    K = k*E(0,1)+l*E(0,2)
    zero(comm(H-A,K)+K-3*K)
    # Distinct images and the third common-kernel pencil.
    p,q,r,t,k,l,u,v = s.symbols('p q r t k l u v')
    P,R,Q,S,K,L = (p*E(0,2), r*E(0,1)+u*E(0,2),
                   q*E(1,2), t*E(1,0)+v*E(1,2),
                   k*E(1,2), l*E(0,2))
    av,hv = s.symbols('a0:8'),s.symbols('h0:8')
    A,H = matrix(av),matrix(hv)
    F = flat([A,H,P,Q,R,S,K,L])
    zero([F[(0,1)][0,0]+p*hv[6], F[(0,1)][0,1]+p*hv[7],
          F[(0,1)][1,2]-p*hv[3], F[(1,0)][1,0]-q*av[6],
          F[(1,0)][1,1]-q*av[7]])
    substitution = {hv[3]:0,hv[6]:0,hv[7]:0,av[6]:0,av[7]:0}
    zero([F[(1,2)][1,2].subs(substitution)+l*av[3]])
    substitution[av[3]]=0
    diagonal = s.diag(*(F[(1,1)][i,i].subs(substitution) for i in range(3)))
    zero(diagonal-r*t*s.diag(-1,1,0))
    print('Equal-image grading contradiction and distinct mixed diagonal obstruction: PASS')


def coincident_mixed_coefficients():
    p,u,r,w,q,v,t,z,k,h,l,j,e,f = s.symbols('p u r w q v t z k h l j e f')
    P,R,Q,S,K,L = (p*E(0,1)+u*E(0,2),r*E(0,1)+w*E(0,2),
                   q*E(0,1)+v*E(0,2),t*E(0,1)+z*E(0,2),
                   k*E(0,2)+h*E(1,2),l*E(0,2)+j*E(1,2))
    zero(R*L-r*j*E(0,2));zero(S*K-t*h*E(0,2))
    # Under upper-triangularity, ad(H-A) has diagonal weights (2,-1,1).
    A=s.diag(-s.Rational(1,3),s.Rational(2,3),-s.Rational(1,3))+e*E(0,1)
    H=s.diag(s.Rational(2,3),-s.Rational(1,3),-s.Rational(1,3))+f*E(0,1)
    F=flat([A,H,P,Q,R,S,K,L])
    zero([F[(2,1)][0,2]-(2*k+h*(f-e)+t*j),
          F[(1,2)][0,2]-(2*l+j*(f-e)-r*h)])
    zero([j*F[(2,1)][0,2]-h*F[(1,2)][0,2]
          -(2*(k*j-l*h)+t*j*j+r*h*h)])
    print('Coincident mixed corner products and two-nonzero-endpoint determinant obstruction: PASS')


def coincident_flat_normal_form():
    p,u,r,w,q,v,h,k,z=s.symbols('p u r w q v h k z')
    P=p*E(0,1)+u*E(0,2);R=r*E(0,1)+w*E(0,2)
    Q=q*E(0,1)+v*E(0,2);S=q*h*E(0,2)
    K=k*E(0,2)+h*E(1,2);L=r*h*E(0,2)/2
    H=s.diag(s.Rational(2,3),-s.Rational(1,3),-s.Rational(1,3))-k*E(0,1)/h+z*E(0,2)
    A=s.diag(-s.Rational(1,3),s.Rational(2,3),-s.Rational(1,3))+k*E(0,1)/h+(p*h+k*v/(h*q))*E(0,2)+v*E(1,2)/q
    matrices=[A,H,P,Q,R,S,K,L]
    for F in flat(matrices).values():zero(F.applyfunc(s.cancel))
    bv=s.symbols('b0:10');B=sum(x*m for x,m in zip(bv,base.monomials))
    T=cubics(matrices,B)
    eb=c*s.diff(B,c)+d*s.diff(B,d)-3*B
    zero([T[2]-(p*c+u*d)*(d*(c+v*d/q)-eb),T[3]+(q*c+v*d)*eb])
    print('All flat equations and independent image-type cubic obstruction: PASS')
    # Negative transpose is used for the flat equations only.
    dual=[-m.T for m in matrices]
    for F in flat(dual).values():zero(F.applyfunc(s.cancel))
    g=s.Matrix([[1,0,0],[k/h,1,0],[-z-v*k/(h*q),-v/q,1]])
    substitution={k:0,v:0,z:0,u:u-v*p/q,w:w-v*r/q}
    simplified=[m.subs(substitution, simultaneous=True) for m in dual]
    for m,expected in zip(dual,simplified):
        zero((g*m*g.inv()-expected).applyfunc(s.cancel))
    zero([p*(w-v*r/q)-(u-v*p/q)*r-(p*w-u*r)])
    Td=cubics(simplified,B)
    zero([Td[3]-q*(-d+h*p-s.diff(B,c)),
          Td[5]-q*h*(3*c-s.diff(B,d))])
    # A compatibility certificate independent of all ten coefficients of B.
    zero([s.diff(Td[3]/q,d)-s.diff(Td[5]/(q*h),c)+4])
    print('Actual target conjugation and independent kernel-type cubic obstruction (-4): PASS')


def main():
    source_boundary_permutations()
    common_space_and_distinct_mixed()
    coincident_mixed_coefficients()
    coincident_flat_normal_form()
    print('Three two-dimensional square-zero boundary configurations: exact checks PASS')


if __name__=='__main__':
    main()
