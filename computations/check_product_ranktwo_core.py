"""Exact certificates for rank-two structures with vanishing pure terms.

Run beside check_product.py; Python 3 and SymPy.  Exhaustiveness is proved
using the pointwise-rank-one structure lemma, not numerical sampling.
"""
import sympy as S


def coefficient_matrix(expressions, variables):
    columns=[S.Poly(S.expand(f),*variables).as_dict() for f in expressions]
    keys=sorted(set().union(*(set(c) for c in columns)))
    return S.Matrix([[c.get(k,0) for c in columns] for k in keys])


def main():
    c,d,k=S.symbols('c d k')
    fields=[(c,0),(0,d),(1,0),(0,1),(d,0),(0,c),(c*c,c*d),(c*d,d*d)]
    def action(v,f):
        p,q=v
        return S.expand(p*S.diff(f,c)+q*S.diff(f,d)-(S.diff(p,c)+S.diff(q,d))*f)
    forms=[('smooth Hesse',1+c**3+d**3-3*k*c*d,2187*(k**3-1)**2),
           ('nodal',d*d-c*c*(c+1),24),('cuspidal',d*d-c**3,36)]
    for name,f,expected in forms:
        matrix=coefficient_matrix([action(v,f) for v in fields],(c,d))
        _,rows=matrix.T.rref()
        assert len(rows)==8
        determinant=S.factor(matrix[list(rows),:].det())
        assert S.expand(determinant-expected)==0
        print(name+': full-rank infinitesimal Poisson action; minor =',determinant)
    a,b,ap,cp,g,u0,u1,v0,v1=S.symbols('a b ap cp g u0 u1 v0 v1')
    l00,l10,l01,l11=S.symbols('l00 l10 l01 l11')
    U=u0+u1*d;V=v0+v1*b;L=l00+l10*b+l01*d+l11*b*d
    F=g*a*c+a*U+c*V+L
    transformed=F.subs({a:ap-V/g,c:cp-U/g},simultaneous=True)
    assert S.cancel(transformed-(g*ap*cp+L-U*V/g))==0
    print('All radial-by-radial tensors: exact block-diagonal shear identity')


if __name__=='__main__':
    main()
