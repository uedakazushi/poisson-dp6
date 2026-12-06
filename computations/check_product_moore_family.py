"""Universal rational Moore family; exact coefficient identities over Q(u,v)."""
import sympy as s
import check_product as p
from check_product_tripleline_kernel import coefficients

def moore(t,x):
    return s.Matrix([[t[0]*x[0],t[1]*x[2],t[2]*x[1]],
      [t[1]*x[1],t[2]*x[0],t[0]*x[2]],
      [t[2]*x[2],t[0]*x[1],t[1]*x[0]]])

def matrices(u,v):
    aa=u**3;bb=v**3
    pp=(aa-2*bb+1)/(v*(aa-1))
    qq=(2*aa-bb-1)/(u*(bb-1))
    rr=(aa+bb-2)/(aa-bb)
    hh=(aa*aa*bb+aa*aa+aa*bb*bb-6*aa*bb+aa+bb*bb+bb)/(u*v)
    d0=hh/((aa-1)*(aa-bb))
    d1=hh/((aa-1)*(bb-1))
    d2=-hh/((aa-bb)*(bb-1))
    assert s.cancel(d0+d1+d2)==0
    return [s.diag(-d2,-d0,-d1),s.diag(d0,d1,d2),
      s.Matrix([[0,-u*rr,0],[0,0,pp],[v*qq,0,0]]),
      s.Matrix([[0,0,-v*rr],[u*pp,0,0],[0,qq,0]]),
      s.Matrix([[0,0,u*pp],[qq,0,0],[0,-v*rr,0]]),
      s.Matrix([[0,v*qq,0],[0,0,-u*rr],[pp,0,0]]),
      s.Matrix([[0,0,-qq],[v*rr,0,0],[0,-u*pp,0]]),
      s.Matrix([[0,-pp,0],[0,0,-v*qq],[u*rr,0,0]])]

def family(u,v):
    lam=(1+u**3+v**3)/(u*v)
    pure=[1,0,0,1,0,-lam,0,0,0,1]
    co=pure+sum([coefficients(m)for m in matrices(u,v)],[])+pure
    return p.sum_objects(zip(co,p.BASIS))

def main():
    u,v=s.symbols('u v')
    pt=family(u,v)
    jac=p.flat(p.jacobi(pt))
    print('Jacobi coefficients before simplification:',len(jac),flush=True)
    for i,z in enumerate(jac.values()):
      assert s.cancel(z)==0
    print('All Jacobi identities hold over Q(u,v).',flush=True)
    x=s.Matrix(s.symbols('x0:3'));x0,a,b=x
    q=[v**3-u**3,u*(1-v**3),v*(u**3-1)]
    M,J=moore([1,u,v],x),moore(q,x)
    f=x0**3+a**3+b**3-(1+u**3+v**3)*x0*a*b/(u*v)
    assert s.expand(M.det()-u*v*f)==0
    assert s.cancel(J.det()-s.prod(q)*f)==0
    m=matrices(u,v)
    U=x0*x0*m[2]+x0*a*m[0]+x0*b*m[4]+a*a*m[6]+a*b*m[7]
    V=x0*x0*m[3]+x0*b*m[1]+x0*a*m[5]+a*b*m[6]+b*b*m[7]
    for z,theta in [(a,V),(b,-U)]:
      identity=u*v*s.prod(q)*f*theta-u*v*f*J.adjugate()*s.diff(J,z)+J.adjugate()*s.diff(M,z)*M.adjugate()*J
      for entry in identity:
        for coeff in s.Poly(s.expand(entry),*x).coeffs():
          assert s.cancel(coeff)==0
    print('Universal Moore right-Maurer-Cartan identity holds.',flush=True)
    h,lam=s.symbols('h lam')
    t=[h,s.Integer(1),-1-lam*h/3]
    doubled=[t[0]*(t[2]**3-t[1]**3),t[1]*(t[0]**3-t[2]**3),t[2]*(t[1]**3-t[0]**3)]
    N=moore(t,x).adjugate()*moore(doubled,x)
    limit=s.diff(N,h).subs(h,0)
    f=x0**3+a**3+b**3-lam*x0*a*b
    gradient=s.Matrix([s.diff(f,z)for z in x])
    assert (limit-x*gradient.T+f*s.eye(3)).applyfunc(s.expand)==s.zeros(3)
    print('Flex limit gives the cubic-gradient gauge exactly.',flush=True)
if __name__=='__main__':main()
