"""Reproducible semisimple symmetry slices; not a component-exhaustion claim.

2026-12-06 / v0.21. Requires SymPy and check_product.py.
A=(ab-1) da^db, B=(k*cd+z) dc^dd, symmetry h_x+alpha*h_y.
Use --alpha 1 --chart open/one_zero/both_zero to regenerate the small
Jacobi systems. The open chart normalizes r26=r37=1; one_zero normalizes
r26=1,r37=0. The simultaneous source/target coordinate exchange covers
the opposite one-zero chart. No finite list here claims global exhaustion.
"""
import argparse
import sympy as s
import check_product as p

WEIGHTS=(0,0,-1,1,-2,2,1,-1)


def build(alpha):
    if alpha==0:
        raise ValueError('alpha=0 also permits non-invariant B and is excluded from this slice.')
    support=[(i,j) for i in range(8) for j in range(8) if WEIGHTS[i]+alpha*WEIGHTS[j]==0]
    variables=s.symbols(' '.join('r%d%d'%ij for ij in support))
    z,k=s.symbols('z k')
    a,b,c,d=[p.variable(i) for i in range(4)]
    A={(0,1):p.add(p.mul(a,b),p.mon(p.ZERO),-1)}
    B={(2,3):p.add({e:k*v for e,v in p.mul(c,d).items()},p.mon(p.ZERO,z))}
    point=p.sum_objects([(1,A),(1,B)]+[(r,p.wedge(p.VX[i],p.VY[j])) for r,(i,j) in zip(variables,support)])
    symmetry=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1]),(alpha,p.VY[0]),(-alpha,p.VY[1])])
    assert not p.lie_derivative(symmetry,point)
    equations=[]
    for value in p.flat(p.jacobi(point)).values():
        value=s.factor(value)
        if value and value not in equations and -value not in equations:
            equations.append(value)
    return variables+(z,k),point,equations


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--alpha',default='1')
    parser.add_argument('--chart',choices=['none','open','one_zero','both_zero'],default='none')
    parser.add_argument('--groebner',action='store_true')
    args=parser.parse_args()
    alpha=s.Rational(args.alpha)
    variables,point,equations=build(alpha)
    if args.chart!='none':
        if alpha!=1:
            raise ValueError('The named charts are currently implemented for alpha=1 only.')
        v={str(r):r for r in variables}
        if args.chart=='open':
            substitutions={v['r26']:1,v['r37']:1}
        elif args.chart=='one_zero':
            substitutions={v['r26']:1,v['r37']:0}
        else:
            substitutions={v['r26']:0,v['r37']:0}
        equations=[s.factor(e.subs(substitutions)) for e in equations]
        equations=list(dict.fromkeys(e for e in equations if e))
        variables=tuple(vv for vv in variables if vv not in substitutions)
    print('alpha =',alpha,'chart =',args.chart)
    print('variables:',','.join(str(v) for v in variables))
    print('Jacobi equations:',len(equations))
    for e in equations:
        print(e)
    if args.groebner:
        gb=s.groebner(equations,*variables,order='grevlex')
        print('Reduced grevlex Groebner basis:',len(gb.polys))
        for e in gb.polys:
            print(s.factor(e.as_expr()))


if __name__=='__main__':
    main()
