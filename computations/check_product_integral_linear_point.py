"""Full Jacobi normal forms for a linear horizontal singular point of rank three.

2026-12-07 / v0.28. Python 3 + SymPy. The two families are necessary inputs
for the remaining integral-residual problem; their component membership is
not certified here. No parameter specialization is used in the elimination.
"""
import sympy as s
import check_product_order_two_pencil_tangent as base

a,b,c,d=base.coords
y=s.symbols('y0:3');Y=s.Matrix(y);K=s.Matrix([1,a,b])
p,h=s.symbols('p h')

for kind,f in [('secant',a*b-1),('tangent',b-a*a)]:
    equations=base.coeffs(list(base.V*K+f*K.diff(a)-s.diff(f,a)*K)+
                          list(base.U*K-f*K.diff(b)+s.diff(f,b)*K))
    solution=next(iter(s.linsolve(equations,base.xs)))
    sub=dict(zip(base.xs,solution))
    free=sorted(set().union(*(q.free_symbols for q in solution)),key=str)
    assert len(free)==19
    U=base.U.subs(sub,simultaneous=True)
    V=base.V.subs(sub,simultaneous=True)
    B=(y[0]*y[1]*y[2]-y[0]**3 if kind=='secant' else
       y[0]**2*y[2]-y[0]*y[1]**2)
    Phi=s.expand(f*B-s.det(s.Matrix.hstack(Y,U*Y,V*Y)))
    gradient=[s.diff(Phi,z).subs(dict(zip(y,K)),simultaneous=True) for z in y]
    solution2=next(iter(s.linsolve(base.coeffs(gradient),free)))
    sub2=dict(zip(free,solution2))
    free2=sorted(set().union(*(q.free_symbols for q in solution2)),key=str)
    assert len(free2)==11
    U=U.subs(sub2,simultaneous=True).applyfunc(s.expand)
    V=V.subs(sub2,simultaneous=True).applyfunc(s.expand)
    base.f=f
    bivector=base.bivector(U,V,B.subs({y[0]:1,y[1]:c,y[2]:d}))
    jacobi=base.coeffs(base.jacobi(bivector),base.coords)
    x=base.xs
    expected=([x[34]*x[43]+1,x[35],x[42],x[50]-x[59]+2,x[51],x[57],x[58],x[61],x[62]]
              if kind=='secant' else
              [x[42]**2-x[43],x[34],x[35]+1,x[50]-x[59],x[51]+2,x[57],x[58],x[61],x[62]])
    G=s.groebner(jacobi,*free2,domain=s.QQ,order='grevlex')
    assert list(G)==list(s.groebner(expected,*free2,domain=s.QQ,order='grevlex'))
    linear=[q for q in expected if s.Poly(q,*free2).total_degree()==1]
    final=dict(zip(free2,next(iter(s.linsolve(linear,free2)))))
    final[x[43]]=-1/x[34] if kind=='secant' else x[42]**2
    rename={x[34]:p,x[42]:p,x[59]:h}
    U=U.subs(final,simultaneous=True).subs(rename).applyfunc(s.factor)
    V=V.subs(final,simultaneous=True).subs(rename).applyfunc(s.factor)
    if kind=='secant':
        wanted_U=s.Matrix([[a*(h-1),-h,0],
                           [a*a*(h-2)+b*p,-a*(h-1),-p],
                           [a*b*h-1,-b*h,0]])
        wanted_V=s.Matrix([[b*(h-1),0,2-h],
                           [a*b*(h-2)+1,0,-a*(h-2)],
                           [b*b*h-a/p,1/p,-b*(h-1)]])
    else:
        wanted_U=s.Matrix([[a*h-1,-h,0],[a*(a*h-1),-a*h,0],
                           [-2*a*a+a*b*h+a*p-b,a-b*h-p,1]])
        wanted_V=s.Matrix([[b*h,-2,-h],[a*b*h+a*p-2*b,-a-p,1-a*h],
                           [-2*a*b+a*p*p+b*b*h-b*p,-b-p*p,a-b*h+p]])
    base.zero(list(U-wanted_U)+list(V-wanted_V))
    pi=base.bivector(U,V,B.subs({y[0]:1,y[1]:c,y[2]:d}))
    base.zero(base.jacobi(pi))
    Phi=s.expand(f*B-s.det(s.Matrix.hstack(Y,U*Y,V*Y)))
    base.zero([s.diff(Phi,z).subs(dict(zip(y,K)),simultaneous=True) for z in y])
    base.zero(list(V*K+f*K.diff(a)-s.diff(f,a)*K)+
              list(U*K-f*K.diff(b)+s.diff(f,b)*K))
    print(kind+': all 64 mixed coefficients, dimensions 19 and 11, exact full Jacobi ideal, two-parameter normal form: PASS')

print('PASS: necessary linear-point inputs. No component exhaustion or new component is asserted.')
