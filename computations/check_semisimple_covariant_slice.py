"""Exact covariant-zero and net loci in the semisimple invariant slice.

Place beside existing product computations and check_product_net_covariants.py.
The result is the scheme equality I_C=(h,delta*(p,r,P,Q,R,theta,delta)),
not merely equality at sampled points.
"""
import sympy as s
from itertools import combinations
import check_product as p
import check_product_net as n
import check_product_bipure as b
from check_product_net_covariants import covariance


def main():
    cs=s.symbols('p q r P Q R theta k00 k01 k10 k11')
    pp,q,r,P,Q,R,theta,k00,k01,k10,k11=cs
    delta=q-Q-2*theta;h=pp*r-P*R-Q*theta-theta**2
    point=p.sum_objects(zip(cs,b.invariant_basis()))
    cx,cy=covariance(point)
    actual=s.groebner(list(cx)+list(cy),*cs[:7])
    expected=s.groebner([h]+[delta*v for v in [pp,r,P,Q,R,theta,delta]],*cs[:7])
    assert list(actual)==list(expected)
    print('Exact equality: I_C=(h, delta*(p,r,P,Q,R,theta,delta)).')
    triples=list(combinations(range(9),3))
    gamma=s.Matrix(p.columns_to_matrix([p.coordinates(n.gaussian([n.BILINEAR[i] for i in t])) for t in triples]))
    pc=gamma.inv()*s.Matrix(p.coordinates(point))
    expected_pc={(0,2,4):-pp,(0,2,6):k00,(0,2,8):k01,(0,4,6):P,
                 (0,4,8):Q+theta,(0,6,8):-k10,(2,4,6):-theta,
                 (2,4,8):R,(2,6,8):-k11,(4,6,8):-r}
    assert [s.factor(v.subs(q,Q+2*theta)) for v in pc]==[expected_pc.get(t,0) for t in triples]
    # The five standard Gr(3,5) equations in this ten-dimensional span.
    relations=[-P*k01+(Q+theta)*k00-k10*pp,
               R*k00+k01*theta-k11*pp,-h,
               -P*k11+k00*r-k10*theta,
               -(Q+theta)*k11+R*k10+k01*r]
    def skew_coordinate(t):
        if len(set(t))<3:return 0
        sign=(-1)**sum(t[i]>t[j] for i in range(3) for j in range(i+1,3))
        return sign*expected_pc.get(tuple(sorted(t)),0)
    actual_relations=set()
    for I in combinations([0,2,4,6,8],2):
        for J in combinations([0,2,4,6,8],4):
            relation=s.expand(sum((-1)**k*skew_coordinate(I+(j,))*
                                  skew_coordinate(J[:k]+J[k+1:]) for k,j in enumerate(J)))
            if relation:actual_relations.update([relation,-relation])
    assert actual_relations=={s.expand(sign*r) for r in relations for sign in [1,-1]}
    values=[0,1,0,0,1,0,0,1,2,3,4]
    special=p.sum_objects(zip(values,b.invariant_basis()))
    xx,yy=covariance(special)
    assert xx==s.zeros(3) and yy==s.zeros(3)
    assert [v.subs(dict(zip(cs,values))) for v in relations]==[1,0,0,0,-4]
    tangent=n.coefficient_matrix([p.flat(n.vector_bivector(v,special)) for v in p.V])
    assert s.Matrix(tangent).rank()==15
    assert p.rank_certificate(p.derivative_matrix(special))[0]==65
    print('Covariant-zero nonnet example: h0(F)=1, Jacobi rank >=65, Pluecker values 1,0,0,0,-4.')

if __name__=='__main__':main()
