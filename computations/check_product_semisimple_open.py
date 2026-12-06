"""Exact classification of the alpha=1 symmetry slice with r26*r37 nonzero.

2026-12-06 / v0.22. Requires SymPy and existing product checkers.
This is an exhaustion of one explicitly specified open symmetry chart,
not of all Poisson structures or of the whole symmetry slice.
The six-variable branch calculations are over QQ; component memberships
use actual net/determinantal families and explicit PGL coordinate maps.
"""
import sympy as s
import check_product as p
from check_product_net import pfaffian

FIELDS=[]
for i,j,sgn in [(1,1,1),(2,2,1),(1,0,1),(2,0,1),(1,2,1),(2,1,1),(0,1,-1),(0,2,-1)]:
 M=s.zeros(3);M[i,j]=sgn;FIELDS.append(M)

def matrixcoords(M):
 return [M[1,1]-M[0,0],M[2,2]-M[0,0],M[1,0],M[2,0],M[1,2],M[2,1],-M[0,1],-M[0,2]]

def clean(P):
 return {ij:qq for ij,po in P.items()if (qq:={ex:s.cancel(co)for ex,co in po.items()if s.cancel(co)!=0})}

def subobj(P,rule):
 return clean({ij:{ex:(co.subs(rule,simultaneous=True)if hasattr(co,'subs')else co)for ex,co in po.items()}for ij,po in P.items()})

def fromcoeffs(coeff):return clean(p.sum_objects(zip(coeff,p.BASIS)))

def fromdict(rule):
 coeff=[0]*84
 coeff[0]=-1;coeff[p.MONOMS.index((1,1))]=1
 coeff[74]=rule.get('z',0);coeff[74+p.MONOMS.index((1,1))]=rule.get('k',0)
 for name,co in rule.items():
  if name.startswith('r'):coeff[10+8*int(name[1])+int(name[2])]=co
 return fromcoeffs(coeff)

def family(T,r,L=None):
 if T==0:
  assert L is not None
  z=r*(L-r)/2
  return fromdict({'r26':1,'r37':1,'k':1,'z':z,'r23':-r,'r32':r,'r00':(L-3*r)/2,'r01':-(L+3*r)/2,'r10':-(L+3*r)/2,'r11':(L-3*r)/2,'r45':1+L,'r54':L-1,'r62':-z,'r73':-z,'r67':-(L+r)/2,'r76':(L+r)/2})
 z=r*(1-r)if T==1 else -(r-1)*(r-2)
 return fromdict({'r26':1,'r37':1,'k':1,'z':z,'r23':T-r,'r32':r,'r00':T-2*r,'r01':T-r,'r10':-r,'r11':T-2*r,'r45':1-r,'r54':-r if T==1 else 2-r,'r62':-z,'r73':-z})

def pure_push(co,G):
 X=s.Matrix(s.symbols('x0 x1 x2'));Y=G.inv()*X
 poly=s.Poly(s.expand(G.det()*sum(co[n]*Y[0]**(3-i-j)*Y[1]**i*Y[2]**j for n,(i,j)in enumerate(p.MONOMS))),*X)
 return [poly.coeff_monomial(X[0]**(3-i-j)*X[1]**i*X[2]**j)for i,j in p.MONOMS]

def push(point,Gx,Gy):
 co=p.coordinates(point)
 Ax=s.Matrix.hstack(*[s.Matrix(matrixcoords(Gx*M*Gx.inv()))for M in FIELDS])
 Ay=s.Matrix.hstack(*[s.Matrix(matrixcoords(Gy*M*Gy.inv()))for M in FIELDS])
 C=s.Matrix(8,8,co[10:74]);D=Ax*C*Ay.T
 return fromcoeffs(pure_push(co[:10],Gx)+list(D)+pure_push(co[74:],Gy))

def normmat(M):
 den=s.ilcm(*[s.denom(v)for row in M for v in row]);return [[int(v*den)for v in row]for row in M]

def affine_expr(po):
 aa=s.symbols('a b c d')
 return s.factor(sum(co*s.prod(v**e for v,e in zip(aa,ex))for ex,co in po.items()))


def hfamily(r):
 return fromdict({'r26':1,'r37':1,'r23':1-r,'r32':r,'r00':-r,'r01':1-2*r,'r10':1-2*r,'r11':1-r,'r45':r-1,'r54':r,'r67':-r,'r76':r-1})


def isolated(lam):
 rho=s.Rational(lam,2)
 return fromdict({'r26':1,'r37':1,'r00':rho,'r01':rho,'r10':-rho,'r11':-rho,'r67':(rho-1)/3,'r76':(rho-1)/3})


def qpoint():
 return fromdict({'r26':1,'r37':1,'k':2,'z':2,'r23':2,'r32':2,'r00':-1,'r10':-1,'r01':1,'r11':1})


def integral_object(P):
 denominator=s.ilcm(*[s.denom(c)for po in P.values()for c in po.values()])
 return {ij:{ex:int(denominator*c)for ex,c in po.items()}for ij,po in P.items()}


def open_chart_algebra():
 from check_product_semisimple_slice import build
 variables,point,equations=build(1)
 names={str(v):v for v in variables}
 x,y,u,v,P,R,e,f,g,h,i,j,k,z=[names[name]for name in ['r00','r01','r10','r11','r23','r32','r45','r54','r62','r67','r73','r76','k','z']]
 substitutions={names['r26']:1,names['r37']:1,u:P-2*R-x,v:2*P-R-y,e:k+x-y,f:-k+P+R+x-y}
 substitutions[g]=(P*substitutions[f]-(x+1)*R)/3
 substitutions[h]=(y-1-substitutions[f])/3
 substitutions[i]=((substitutions[v]-1)*P-R*substitutions[e])/3
 substitutions[j]=(substitutions[e]-substitutions[u]-1)/3
 # Necessity of all eight elimination formulas: at each stage an original
 # Jacobi coefficient, after the preceding substitutions, is a nonzero
 # rational constant times (variable - displayed expression).  No parameter
 # is inverted.  The reverse implication follows by polynomial substitution.
 previous={names['r26']:1,names['r37']:1}
 elimination_certificate=[]
 for variable in [u,v,e,f,g,h,i,j]:
  relation=variable-substitutions[variable]
  witness=None
  for number,eq in enumerate(equations):
   reduced=s.expand(eq.subs(previous,simultaneous=True))
   multiplier=s.expand(reduced).coeff(variable)
   if multiplier!=0 and multiplier.is_Rational and s.expand(reduced-multiplier*relation)==0:
    witness=(str(variable),number,multiplier)
    break
  assert witness is not None, variable
  elimination_certificate.append(witness)
  previous[variable]=substitutions[variable]
 print('Original Jacobi coefficients certify the eight successive eliminations:',elimination_certificate)
 E=[s.expand(ei.subs(substitutions,simultaneous=True))for ei in equations]
 def gb(polys,vs):return s.groebner(polys,*vs,domain=s.QQ,order='grevlex')
 def equal_ideals(A,B,vs):
  assert gb(A,vs).polys==gb(B,vs).polys
 G=gb(E,[z,k,x,y,P,R])
 assert G.reduce((k-1)*(k-z))[1]==0
 Ez=[ei.subs(z,k)for ei in E]
 Gz=gb(Ez,[x,y,P,R,k])
 assert Gz.reduce(k*(k-1)*(k-2))[1]==0
 E1=[ei.subs(k,1)for ei in E]
 G1=gb(E1,[x,y,P,R,z]);t=P+R
 assert G1.reduce(t*(t-1)*(t-3))[1]==0
 for T in [0,1,3]:
  branch=[ei.subs(P,T-R)for ei in E1]
  target=([x+y+3*R,z+y*R+2*R**2,4*y**2+12*y*R+8*R**2-1]if T==0 else
          [x+2*R-T,y+R-T,z+R**2-T*R+(0 if T==1 else 2)])
  equal_ideals(branch,target,[x,y,z,R])
 E0=[ei.subs({k:0,z:0})for ei in E]
 target0=[x-y+P,(y+2*R-1)*(2*y-4*R+1),y*P-P-2*R**2+2*R,
          R*(y+2*R-1),(P-R)*(P+R-1),R*(P+R-1)]
 equal_ideals(E0,target0,[x,y,P,R])
 E2=[ei.subs({k:2,z:2})for ei in E]
 equal_ideals(E2,[x+1,y-1,P-2,R-2],[x,y,P,R])
 print('Exact QQ branch identities: k=1 gives t=0,1,3; k=z gives k=0,1,2.')
 print('All branch ideals match the displayed small generators; no division by P-R or saturation is used.')


def check_memberships(show=False):
 import check_product_conic_component as C
 import check_product_net as net
 from check_product_conic_log_components import family_basis
 from check_product_translation_components import swap
 from check_product_determinantal_chart import columns,tf
 R,L=s.symbols('r L')
 cp=family(0,R,L)
 conic=s.groebner([L**2-R**2-1],L,R,domain=s.QQ)
 assert all(conic.reduce(s.expand(c))[1]==0 for c in p.flat(p.jacobi(cp)).values())
 Xc=s.Matrix([[-2,-2,0],[4,12,48],[1,-1,-4]])
 Yc=s.Matrix([[-4,0,0],[12,24,48],[1,-2,4]])
 cpoint=family(0,s.Rational(3,4),s.Rational(-5,4))
 assert clean(p.sum_objects([(s.Rational(1,4),push(C.family(1,3),Xc,Yc))]))==cpoint
 assert p.analyze('known C point (1,3)',C.family(1,3),C.derivatives(1,3),expected=17,show=show)==(67,17,70,67)
 dc={ij:{ex:s.diff(co,R)-s.Rational(3,5)*s.diff(co,L)for ex,co in po.items()}for ij,po in cp.items()}
 dc=integral_object(subobj(dc,{R:s.Rational(3,4),L:s.Rational(-5,4)}))
 ic=integral_object(cpoint)
 assert p.analyze('t=0 open-chart sweep',ic,[ic,dc],expected=17,show=show)[:2]==(67,17)
 print('The irreducible t=0 family meets a unique smooth point of C; its sweep equals C.')

 # A boundary with only one root-direction coupling; all 84 coefficients
 # have removable denominators after the indicated target scaling.
 u0=s.symbols('u',nonzero=True)
 rr=2*u0**2/(1-u0**4);ll=(1+u0**4)/(1-u0**4);sc=(1+u0**2)/u0
 moving=push(family(0,rr,ll),s.eye(3),s.diag(1,sc,sc))
 limits=[]
 for co in p.coordinates(moving):
  co=s.cancel(co);num,den=s.fraction(co)
  assert den.subs(u0,0)!=0
  limits.append(s.cancel(num.subs(u0,0)/den.subs(u0,0)))
 boundary=fromcoeffs(limits)
 half=s.Rational(1,2)
 candidate=fromdict({'k':1,'z':1,'r00':half,'r01':-half,'r10':-half,'r11':half,'r45':1})
 assert push(boundary,s.diag(1,1/s.sqrt(2),s.sqrt(2)),s.eye(3))==candidate
 assert p.rank_certificate(normmat(p.derivative_matrix(candidate)))[0]==67
 print('The minimal/minimal boundary f+(cd+1)+(h_x wedge h_y)/2+V4 wedge W5 belongs to C.')

 a,b,c,d=[p.variable(i)for i in range(4)];one=p.mon(p.ZERO)
 fs=[p.add(p.add(one,p.mul(a,d)),p.mul(b,c),-1),p.add(c,a,-R),p.add(d,b,1-R)]
 assert clean(p.sum_objects([(-1,net.gaussian(fs))]))==family(1,R)
 np=family(1,4)
 nf=[{ex:co.subs(R,4)if hasattr(co,'subs')else co for ex,co in f.items()}for f in fs]
 directions=[]
 for ii in range(3):
  for monomial in net.BILINEAR:
   replaced=nf[:];replaced[ii]=monomial
   directions.append(p.sum_objects([(-1,net.gaussian(replaced))]))
 assert p.analyze('t=1 net point',np,directions,expected=19,show=show)[:2]==(65,19)
 print('t=1 identity: -Gaussian(1+ad-bc, c-ra, d+(1-r)b).')

 aa,bb,cc,dd=s.symbols('a b c d');x=s.Matrix([1,aa,bb]);y=s.Matrix([1,cc,dd])
 gradient=s.Matrix([aa*bb-3,bb,aa])
 U=s.Matrix([0,0,1])*gradient.T-s.Rational(1,2)*x*gradient.diff(bb).T
 V=-s.Matrix([0,1,0])*gradient.T+s.Rational(1,2)*x*gradient.diff(aa).T
 expr={(0,1):aa*bb-1,(2,3):cc*dd-1}
 for off,M in [(0,U),(1,V)]:
  vec=M*y
  for ii in [1,2]:expr[off,ii+1]=s.expand(vec[ii]-y[ii]*vec[0])
 gp={ij:dict(s.Poly(value,aa,bb,cc,dd).terms())for ij,value in expr.items()}
 jp=family(3,s.Rational(3,2))
 assert push(gp,s.eye(3),s.diag(2,1,-1))==jp
 assert not clean(p.jacobi(family(3,R)))
 cert=p.rank_certificate(normmat(p.derivative_matrix(jp)))
 assert cert[0]==65
 print('t=3 at r=3/2 is a known gradient point of J; J65 minor mod101 =',cert[3])
 print('Known dim(J)=19 gives the upper bound and unique smooth component at this point.')

 hp=swap(hfamily(R));co=p.coordinates(hp);scale=-1;A0=s.diag(-1,1,1)
 mixed=s.Matrix(8,8,co[10:74])
 T=[tf(sum((mixed[i,j]*FIELDS[i]for i in range(8)),s.zeros(3)))for j in range(8)]
 Q=[-A0*Tj*A0 for Tj in T]
 GL,LL=Q[3],Q[2]
 assert all((Cj-Qj).applyfunc(s.factor)==s.zeros(3)for Cj,Qj in zip(columns(LL,GL),Q))
 Y0,Y1,Y2=s.symbols('Y0 Y1 Y2')
 D=A0*(Y0*s.eye(3)+Y1*GL-Y2*LL)
 expected=s.Matrix([[-Y0,Y2,-Y1],[-R*Y1,Y0,0],[(1-R)*Y2,0,Y0]])
 assert (D-expected).applyfunc(s.expand)==s.zeros(3) and s.factor(D.det()-Y0*(Y1*Y2-Y0**2))==0
 print('k=z=0 curve = swap Phi(D_r), hence belongs to H_x for every r.')

 G=s.Matrix([[0,1,0],[1,0,0],[0,0,2]])
 T0=s.Matrix([[0,1,0],[0,0,1],[1,0,0]])
 hh=p.vector_sum([(-1,p.VY[0]),(-2,p.VY[1])])
 by={(2,3):p.add({ex:2*co for ex,co in p.cubic_polynomial((1,1),2).items()},p.cubic_polynomial((3,0),2),-1)}
 cases=[(2,p.vector_sum([(2,p.VY[6])]),p.vector_sum([(-1,p.VY[5])])),
        (-1,p.vector_sum([(2,p.VY[6]),(-2,p.VY[4])]),p.vector_sum([(-1,p.VY[2]),(-1,p.VY[5])]))]
 for lam,V1,V2 in cases:
  rp=p.sum_objects([(1,by),(-lam,p.wedge(p.VX[0],hh)),(1,p.wedge(p.VX[4],V1)),(1,p.wedge(p.VX[2],V2))])
  assert clean(p.sum_objects([(s.Rational(-1,2),swap(push(rp,T0,G)))]))==isolated(lam)
 print('The two k=z=0 isolated points are in E_{2,y} and E_{-1,y}.')

 q0,q1=family_basis();qq=swap(p.sum_objects([(1,q0),(-1,q1)]))
 Xq=s.Matrix([[0,0,2],[-4,4,-4],[1,1,-1]])
 Yq=s.Matrix([[-2,0,2],[4,8,4],[-1,2,-1]])
 assert clean(p.sum_objects([(s.Rational(1,2),push(qq,Xq,Yq))]))==qpoint()
 print('k=z=2 point is an explicit transform of swap(q_-1), hence in Q_rs.')


def main(show=False):
 open_chart_algebra()
 check_memberships(show)
 print('The r26*r37 != 0 alpha=1 symmetry chart is exhausted by seven displayed pieces in known components.')


if __name__=='__main__':
 import argparse
 parser=argparse.ArgumentParser();parser.add_argument('--certificates',action='store_true')
 main(parser.parse_args().certificates)
