"""Bounded exact study of the Casimir tangent cone (Python 3 + SymPy).

Independent of pickle/data files. Imports the integral basis and brackets
from check_product.py. Tests one explicit tangent direction through order 3.
"""
from itertools import combinations
import sympy as s
from check_product import (PAIRS,TRIPLES,BASIS,TARGET,TKEYS,add,mul,flat,
    coordinates,columns_to_matrix,rank_certificate,casimir_example,wedge,
    jacobi,jacobi_derivative,derivative_matrix,sum_objects)

def diagonal_trivectors(diag):
    columns=[]
    for i,j,k in combinations(range(8),3):
        result={}
        for a,b,c in TRIPLES:
            p={}
            for ii,jj,kk,sign in ((a,b,c,1),(b,c,a,1),(c,a,b,1),
                                  (a,c,b,-1),(c,b,a,-1),(b,a,c,-1)):
                p=add(p,mul(diag[i].get(ii,{}),
                            mul(diag[j].get(jj,{}),diag[k].get(kk,{}))),sign)
            if p: result[a,b,c]=p
        columns.append(coordinates(result,TARGET,TKEYS))
    return s.Matrix(columns_to_matrix(columns))

def main():
    pi,diag=casimir_example()
    J0=derivative_matrix(pi); J=s.Matrix(J0)
    rank,rows,cols,det=rank_certificate(J0)
    assert rank==55
    kernel=[coordinates(pi)]
    kernel += [coordinates(wedge(diag[i],diag[j]))
               for i,j in combinations(range(8),2)]
    K0=columns_to_matrix(kernel)
    assert rank_certificate(K0)[0]==29
    assert J*s.Matrix(K0)==s.zeros(160,29)
    A=J[:,cols]
    inverse=A[rows,:].inv()

    # Exact equality im d_pi = diagonal action of wedge^3 sl3.
    T=diagonal_trivectors(diag)
    lift=inverse*T[rows,:]
    assert A*lift==T
    assert rank_certificate([list(map(int,row)) for row in T.tolist()])[0]==55
    print('all 56 diagonal trivectors lie in im J over Q; both images dimension 55',
          flush=True)
    print('preimage denominators:',sorted(set(x.q for x in lift)),flush=True)

    coefficients=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,
                  47,53,59,61,67,71,73,79,83,89,97,101,103,107]
    epsilon=sum_objects(zip(coefficients,
                         [wedge(diag[i],diag[j]) for i,j in combinations(range(8),2)]))
    e=s.Matrix(coordinates(epsilon)); assert J*e==s.zeros(160,1)
    q=s.Matrix(coordinates(jacobi(epsilon),TARGET,TKEYS))
    k=s.zeros(84,1)
    solution=-inverse*q[rows,:]
    for i,value in zip(cols,solution): k[i]=value
    assert J*k+q==s.zeros(160,1)
    kappa=sum_objects(zip(k,BASIS))
    cubic=s.Matrix(coordinates(jacobi_derivative(epsilon,kappa),TARGET,TKEYS))
    denominator=s.ilcm(*[x.q for x in cubic])
    cubic_integer=[int(denominator*x) for x in cubic]
    augmented=[row+[c] for row,c in zip(J0,cubic_integer)]
    certificate=rank_certificate(augmented)
    assert certificate[0]==56 and certificate[3]==39 and denominator==3
    print('second-order lift solved exactly; kappa denominators:',
          sorted(set(x.q for x in k)),flush=True)
    print('third obstruction: augmented rank mod101=',certificate[0],
          '; minor=',certificate[3],'; denominator=',denominator,flush=True)
    if certificate[0]>55:
        print('nonzero intrinsic cubic obstruction over Q',flush=True)
    else:
        third_lift=-inverse*cubic[rows,:]
        if A*third_lift+cubic==s.zeros(160,1):
            print('third obstruction also vanishes over Q for this direction',flush=True)
        else:
            print('mod101 did not detect the remaining rational obstruction',flush=True)

if __name__=='__main__': main()
