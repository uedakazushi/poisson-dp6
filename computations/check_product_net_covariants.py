"""Exact symbolic checks; requires sympy and existing product computations.

The 18-variable chart [I_3 | Z] is dense in Gr(3,9).  A homogeneous
quadratic vanishing on this chart vanishes on its affine Pluecker cone.
No numerical sampling is used in the net-vanishing assertion.
"""
import sys

import sympy as s
from itertools import combinations
import check_product as p
import check_product_net as n
import check_product_triangle_ranktwo as tr


def matrix_unit(i,j):
    m=s.zeros(3);m[i,j]=1;return m
I=s.eye(3)
E=matrix_unit
M=[3*E(1,1)-I,3*E(2,2)-I,3*E(1,0),3*E(2,0),
   3*E(1,2),3*E(2,1),-3*E(0,1),-3*E(0,2)]
K=[[s.trace(a*b) for b in M] for a in M]


def covariant_from_mixed(r):
    # Matrices M are three times the trace-free projective generators;
    # the result is 81 times the covariance in the text.
    x=s.zeros(3);y=s.zeros(3)
    for i in range(8):
        for k in range(8):
            h=sum(r[i][j]*r[k][l]*K[j][l]
                  for j in range(8) for l in range(8) if K[j][l])
            hh=sum(r[j][i]*r[l][k]*K[j][l]
                   for j in range(8) for l in range(8) if K[j][l])
            x+=h*(M[i]*M[k]);y+=hh*(M[i]*M[k])
    x-=s.trace(x)*I/3;y-=s.trace(y)*I/3
    return x.applyfunc(s.expand)/81,y.applyfunc(s.expand)/81


def covariance(pi):
    co=p.coordinates(pi)
    return covariant_from_mixed([co[10+8*i:18+8*i] for i in range(8)])


def main():
    z=s.symbols('z:18')
    chart=s.eye(3).row_join(s.Matrix(3,6,z))
    triples=list(combinations(range(9),3))
    pluecker=[chart[:,t].det() for t in triples]
    gamma=s.Matrix(p.columns_to_matrix([
        p.coordinates(n.gaussian([n.BILINEAR[i] for i in t]))
        for t in triples]))
    coordinates=gamma*s.Matrix(pluecker)
    x,y=covariant_from_mixed([[coordinates[10+8*i+j] for j in range(8)] for i in range(8)])
    assert x==s.zeros(3) and y==s.zeros(3)
    print('All 16 quadratic adjoint covariants vanish identically on the 18-variable net chart.')

    H=p.vector_sum([(-1,p.VX[0]),(-2,p.VX[1]),(-1,p.VY[0]),(-2,p.VY[1])])
    Efield=p.vector_sum([(1,p.VX[2]),(1,p.VX[5]),(1,p.VY[2]),(1,p.VY[5])])
    affine=p.wedge(H,Efield)
    assert not p.jacobi(affine) and not n.pfaffian(affine)
    x,y=covariance(affine)
    assert x==2*E(2,0) and y==2*E(2,0)
    print('Principal affine wedge: C_x=C_y=2 E_20, hence outside the net cone.')

    point=p.sum_objects(zip([2,3,5,7,11,13],tr.triangle_family()))
    x,y=covariance(point)
    BM=s.Matrix.hstack(*[m.reshape(9,1)/3 for m in M])
    cx=BM.gauss_jordan_solve(x.reshape(9,1))[0]
    cy=BM.gauss_jordan_solve(y.reshape(9,1))[0]
    vx=p.vector_sum(zip(cx,p.VX));vy=p.vector_sum(zip(cy,p.VY))
    images=[p.flat(n.vector_bivector(v,point)) for v in [vx,vy]]
    mat=s.Matrix(n.coefficient_matrix(images))
    assert mat.rank()==2
    print('Triangle point: no nonzero scalar combination of (C_x,0) and (0,C_y) is tangent.')


    # Vanishing of all 16 covariants does not characterize the net cone,
    # even after imposing Jacobi and pointwise rank <= 2.
    eta=s.symbols('eta')
    zfield=p.vector_sum([(1,p.VX[2]),(1,p.VX[5]),(1,p.VY[2]),(1,p.VY[5])])
    yfield=p.vector_sum([(1,p.VX[3]),(eta,p.VY[3])])
    pencil=p.wedge(zfield,yfield)
    assert not p.jacobi(pencil) and not n.pfaffian(pencil)
    cx,cy=covariance(pencil)
    assert cx==s.zeros(3) and cy==s.zeros(3)
    pl=gamma.inv()*s.Matrix(p.coordinates(pencil))
    expected={(0,1,2):1,(0,1,4):-1,(0,1,6):-eta,
              (0,2,3):1,(0,3,4):-eta,(0,3,6):eta}
    assert list(pl)==[expected.get(t,0) for t in triples]
    pp=dict(zip(triples,pl))
    relation=-pp[0,1,2]*pp[0,3,4]+pp[0,1,3]*pp[0,2,4]-pp[0,1,4]*pp[0,2,3]
    assert s.expand(relation)==eta+1
    special=p.wedge(zfield,p.vector_sum([(1,p.VX[3]),(-1,p.VY[3])]))
    f1=p.add(n.BILINEAR[1],n.BILINEAR[3],-1)
    f2=p.add(p.add(n.BILINEAR[6],n.BILINEAR[2]),n.BILINEAR[4],-1)
    assert special==n.gaussian([n.BILINEAR[0],f1,f2])
    print('Covariant-zero pencil: Jacobi=Pfaffian=C_x=C_y=0 universally; net iff eta=-1.')

if __name__=='__main__':main()
