"""Sparse exact Schouten computations on P^2 x P^2 (Python 3 only).

The four affine coordinates are (a,b,c,d); x=(1,a,b), y=(1,c,d).
All polynomial and tangent computations are integral. Rank lower bounds are
certified by nonzero minors modulo 101; exact kernel inclusions supply upper
bounds when a parameterized Poisson family has the expected dimension.

Basis order: 10 pure-x cubics, 64 mixed vector-field products, 10 pure-y
cubics. Cubic monomials use (i,j) in lexicographic order with i+j <= 3.
The eight projective vector fields are E11,E22,E10,E20,E12,E21,-E01,-E02
(scalar matrices act trivially).
The target order is (10 pure-x cubics)x(8 y-fields), then
(8 x-fields)x(10 pure-y cubics), of dimensions 80+80.
"""
from itertools import combinations
from argparse import ArgumentParser

N = 4
ZERO = (0,)*N
PAIRS = tuple(combinations(range(N), 2))
TRIPLES = tuple(combinations(range(N), 3))
MONOMS = tuple((i,j) for i in range(4) for j in range(4-i))
PRIME = 101

def add(p,q,scale=1):
    r=p.copy()
    for e,c in q.items():
        r[e]=r.get(e,0)+scale*c
        if not r[e]: del r[e]
    return r

def mul(p,q):
    r={}
    for e,c in p.items():
        for f,d in q.items():
            g=tuple(x+y for x,y in zip(e,f))
            r[g]=r.get(g,0)+c*d
    return {e:c for e,c in r.items() if c}

def deriv(p,k):
    r={}
    for e,c in p.items():
        if e[k]:
            f=list(e); f[k]-=1
            r[tuple(f)]=c*e[k]
    return r

def mon(e,coefficient=1):
    return {tuple(e):coefficient} if coefficient else {}

def variable(k):
    e=[0]*N; e[k]=1
    return mon(e)

def sum_objects(objects):
    r={}
    for c,obj in objects:
        if not c: continue
        for key,p in obj.items():
            q=add(r.get(key,{}),p,c)
            if q: r[key]=q
            elif key in r: del r[key]
    return r

def skew_component(p,i,j):
    if i==j: return {}
    if i<j: return p.get((i,j),{})
    return {e:-c for e,c in p.get((j,i),{}).items()}

def vector_fields(offset):
    a,b=variable(offset),variable(offset+1)
    one=mon(ZERO)
    return [
        {offset:a}, {offset+1:b}, {offset:one}, {offset+1:one},
        {offset:b}, {offset+1:a},
        {offset:mul(a,a),offset+1:mul(a,b)},
        {offset:mul(a,b),offset+1:mul(b,b)}
    ]

# The last two matrices E01,E02 induce minus the displayed fields; use
# their negatives, still a global integral basis. This simplifies extraction.
VX,VY=vector_fields(0),vector_fields(2)
V=VX+VY

def wedge(v,w):
    r={}
    for i,j in PAIRS:
        q=add(mul(v.get(i,{}),w.get(j,{})),
              mul(v.get(j,{}),w.get(i,{})),-1)
        if q: r[i,j]=q
    return r

def vector_sum(terms):
    result={}
    for c,v in terms:
        for i,p in v.items():
            result[i]=add(result.get(i,{}),p,c)
    return {i:p for i,p in result.items() if p}

def cubic_polynomial(m,offset):
    e=[0]*N; e[offset:offset+2]=m
    return mon(e)

BASIS=[{(0,1):cubic_polynomial(m,0)} for m in MONOMS]
BASIS += [wedge(v,w) for v in VX for w in VY]
BASIS += [{(2,3):cubic_polynomial(m,2)} for m in MONOMS]
assert len(BASIS)==84

def target_basis():
    result=[]
    for m in MONOMS:
        p=cubic_polynomial(m,0)
        for v in VY:
            result.append({(0,1,k):mul(p,q) for k,q in v.items()})
    for v in VX:
        for m in MONOMS:
            p=cubic_polynomial(m,2)
            result.append({(k,2,3):mul(p,q) for k,q in v.items()})
    return result

TARGET=target_basis()
assert len(TARGET)==160

def flat(obj):
    return {(idx,e):c for idx,p in obj.items() for e,c in p.items()}

def coordinate_keys(basis):
    dictionaries=[flat(b) for b in basis]
    counts={}
    for d in dictionaries:
        for key in d: counts[key]=counts.get(key,0)+1
    keys=[]
    for d in dictionaries:
        key=next(k for k in sorted(d) if counts[k]==1 and d[k]==1)
        keys.append(key)
    assert len(set(keys))==len(keys)
    return keys

BKEYS=coordinate_keys(BASIS)
TKEYS=coordinate_keys(TARGET)

def coordinates(obj,basis=BASIS,keys=BKEYS):
    d=flat(obj)
    c=[d.get(key,0) for key in keys]
    assert sum_objects(zip(c,basis))==obj, 'expression outside global basis'
    return c

def jacobi(pi):
    result={}
    for i,j,k in TRIPLES:
        q={}
        for u,v,w in ((i,j,k),(j,k,i),(k,i,j)):
            for l in range(N):
                q=add(q,mul(skew_component(pi,u,l),
                            deriv(skew_component(pi,v,w),l)))
        if q: result[i,j,k]=q
    return result

def jacobi_derivative(pi,rho):
    result={}
    for i,j,k in TRIPLES:
        q={}
        for u,v,w in ((i,j,k),(j,k,i),(k,i,j)):
            for l in range(N):
                q=add(q,mul(skew_component(pi,u,l),
                            deriv(skew_component(rho,v,w),l)))
                q=add(q,mul(skew_component(rho,u,l),
                            deriv(skew_component(pi,v,w),l)))
        if q: result[i,j,k]=q
    return result

def lie_derivative(v,pi):
    result={}
    for i,j in PAIRS:
        q={}
        for l in range(N):
            q=add(q,mul(v.get(l,{}),deriv(pi.get((i,j),{}),l)))
            q=add(q,mul(skew_component(pi,l,j),deriv(v.get(i,{}),l)),-1)
            q=add(q,mul(skew_component(pi,i,l),deriv(v.get(j,{}),l)),-1)
        if q: result[i,j]=q
    return result

def columns_to_matrix(columns):
    return [list(row) for row in zip(*columns)]

def derivative_matrix(pi):
    return columns_to_matrix([coordinates(jacobi_derivative(pi,b),TARGET,TKEYS)
                              for b in BASIS])

def parameter_matrix(pi,parameters):
    columns=[coordinates(p) for p in parameters]
    columns += [coordinates(lie_derivative(v,pi)) for v in V]
    return columns_to_matrix(columns)

def rank_certificate(matrix,p=PRIME):
    a=[[c%p for c in row] for row in matrix]
    ids=list(range(len(a))); rows=[]; cols=[]; rank=0
    for col in range(len(a[0])):
        pivot=next((i for i in range(rank,len(a)) if a[i][col]),None)
        if pivot is None: continue
        a[rank],a[pivot]=a[pivot],a[rank]
        ids[rank],ids[pivot]=ids[pivot],ids[rank]
        rows.append(ids[rank]); cols.append(col)
        inv=pow(a[rank][col],-1,p)
        a[rank]=[(c*inv)%p for c in a[rank]]
        for i in range(rank+1,len(a)):
            value=a[i][col]
            if value:
                a[i]=[(x-value*y)%p for x,y in zip(a[i],a[rank])]
        rank+=1
    minor=[[matrix[i][j] for j in cols] for i in rows]
    determinant=det_mod(minor,p)
    assert determinant
    return rank,rows,cols,determinant

def det_mod(matrix,p=PRIME):
    a=[[c%p for c in row] for row in matrix]; result=1
    for col in range(len(a)):
        pivot=next((i for i in range(col,len(a)) if a[i][col]),None)
        if pivot is None: return 0
        if pivot!=col:
            a[col],a[pivot]=a[pivot],a[col]; result=-result
        value=a[col][col]; result=result*value%p
        inv=pow(value,-1,p)
        for i in range(col+1,len(a)):
            factor=a[i][col]*inv%p
            if factor:
                a[i]=[(x-factor*y)%p for x,y in zip(a[i],a[col])]
    return result%p

def annihilates(jacobian,parameters):
    columns=list(zip(*parameters))
    return all(sum(x*y for x,y in zip(row,col))==0
               for row in jacobian for col in columns)

def analyze(name,pi,parameters,expected=None,show=False):
    assert not jacobi(pi), (name,'not Poisson',jacobi(pi))
    J=derivative_matrix(pi)
    D=parameter_matrix(pi,parameters)
    assert annihilates(J,D)
    rj,jr,jc,jdet=rank_certificate(J)
    rd,dr,dc,ddet=rank_certificate(D)
    print(f'{name}: J rank >= {rj}; family differential rank >= {rd}; '
          f'minors mod{PRIME}: {jdet}, {ddet}')
    if expected is not None:
        assert (rj,rd)==(84-expected,expected)
    if rj+rd==84:
        print(f'  exact ranks over Q: J={rj}, kernel={rd}, family={rd}')
    if show:
        print('  J minor rows:',jr)
        print('  J minor cols:',jc)
        print('  family minor rows:',dr)
        print('  family minor cols:',dc)
    return (rj,rd,jdet,ddet)

def toric_example():
    eulers=[VX[0],VX[1],VY[0],VY[1]]
    parameters=[wedge(eulers[i],eulers[j]) for i,j in PAIRS]
    # Pair order 01,02,03,12,13,23. Pfaffian=2*13-3*11+5*7=28.
    coefficients=[2,3,5,7,11,13]
    pi=sum_objects(zip(coefficients,parameters))
    return pi,parameters

def collinear_example():
    # U=<E01,E02> up to harmless signs. Binary homogeneous cubics in x1,x2.
    pure=[{(0,1):cubic_polynomial(m,0)} for m in MONOMS if sum(m)==3]
    mixed=[wedge(v,w) for v in VX[6:] for w in VY]
    parameters=pure+mixed
    coefficients=[1,0,0,1, 1,3,0,0,0,0,0,0, 0,0,1,0,0,1,0,1]
    return sum_objects(zip(coefficients,parameters)),parameters

def check_collinear_double(show=False):
    pi,parameters=collinear_example()
    assert analyze('collinear',pi,parameters,show=show)==(61,22,69,2)
    # An integral normal tangent vector. Its invariant formula in another
    # affine chart, and its globality for arbitrary family parameters, are
    # proved in papers/sections/product_classification.tex. Pure-y component is Y1 wedge Y2.
    entries={5:3,12:-1,15:-2,17:3,20:-1,23:-2,25:3,
             42:1,43:3,52:1,55:1,57:1,75:-3,80:-2,81:1}
    extra=[entries.get(i,0) for i in range(84)]
    epsilon=sum_objects(zip(extra,BASIS))
    J=derivative_matrix(pi); D=parameter_matrix(pi,parameters)
    assert all(sum(x*y for x,y in zip(row,extra))==0 for row in J)
    K=[row+[e] for row,e in zip(D,extra)]
    rk,kr,kc,kdet=rank_certificate(K)
    assert rk==23
    obstruction=coordinates(jacobi(epsilon),TARGET,TKEYS)
    augmented=[row+[q] for row,q in zip(J,obstruction)]
    ra,ar,ac,adet=rank_certificate(augmented)
    assert ra==62 and adet==35
    print(f'  normal tangent adds rank 23 (minor {kdet}); '
          f'quadratic obstruction adds rank 62 (minor {adet})')
    print('  exact rank J=61; the normal tangent is quadratically obstructed')
    if show:
        print('  augmented J minor rows:',ar)
        print('  augmented J minor cols:',ac)
    return pi,epsilon

def conic_examples():
    ax={(0,1):add(cubic_polynomial((1,1),0),cubic_polynomial((3,0),0),-1)}
    by={(2,3):add(cubic_polynomial((1,1),2),cubic_polynomial((3,0),2),-1)}
    hx=vector_sum([(1,VX[0]),(2,VX[1])])
    hy=vector_sum([(1,VY[0]),(2,VY[1])])
    cross=wedge(hx,hy)
    cc=[ax,by,cross]
    tx={(0,1):cubic_polynomial((1,1),0)}
    tc=[tx,by,wedge(VX[0],hy),wedge(VX[1],hy)]
    return ((sum_objects(zip([2,3,5],cc)),cc),
            (sum_objects(zip([2,3,5,7],tc)),tc))

def casimir_example():
    terms=[(2,wedge(VX[0],VY[0])),(1,wedge(VX[0],VY[1])),
           (1,wedge(VX[1],VY[0])),(2,wedge(VX[1],VY[1]))]
    terms += [(1,wedge(VX[i],VY[i])) for i in range(2,8)]
    pi=sum_objects(terms)
    # Diagonal sl3 acts on the second factor by the dual representation.
    dual=[(0,-1),(1,-1),(6,1),(7,1),(5,-1),(4,-1),(2,1),(3,1)]
    diag=[vector_sum([(1,VX[i]),(c,VY[j])]) for i,(j,c) in enumerate(dual)]
    return pi,diag

def check_casimir():
    pi,diag=casimir_example(); assert not jacobi(pi)
    assert all(not lie_derivative(d,pi) for d in diag)
    J=derivative_matrix(pi)
    kernel=[pi]+[wedge(diag[i],diag[j]) for i,j in combinations(range(8),2)]
    K=columns_to_matrix([coordinates(e) for e in kernel])
    assert annihilates(J,K)
    rj=rank_certificate(J); rk=rank_certificate(K)
    assert rj[0]==55 and rk[0]==29
    mixed=[coordinates(pi)[10+8*i:18+8*i] for i in range(8)]
    assert rank_certificate(mixed)[0]==8
    print(f'Casimir: exact J rank 55 and tangent dimension 29; '
          f'mixed rank 8; minors mod{PRIME}: {rj[3]}, {rk[3]}')

def monopole_family():
    """Four mutually compatible pure mixed Poisson structures.

    With first coordinates (u,v), second coordinates (a,b), their 2x2
    mixed coefficient matrices are displayed in monopole_component.tex.
    The first member is the independently supplied charge-three monopole
    example; its three compatible directions were found from ker(J).
    """
    terms=[(1,wedge(VX[2],VY[4])),(1,wedge(VX[2],VY[3])),
           (1,wedge(VX[3],VY[2])),(-1,wedge(VX[0],VY[5])),
           (-1,wedge(VX[5],VY[0])),(-1,wedge(VX[5],VY[1])),
           (1,wedge(VX[4],VY[6])),(1,wedge(VX[1],VY[7])),
           (-1,wedge(VX[1],VY[5]))]
    pi=sum_objects(terms)
    entries=[{14:1,22:1,42:1,43:1},
             {44:1,62:1,67:1},
             {12:-1,20:-1,45:-1,58:1,71:1}]
    extra=[sum_objects((c,BASIS[i]) for i,c in d.items()) for d in entries]
    return [pi]+extra

def check_monopole_component(show=False):
    parameters=monopole_family()
    for p in parameters: assert not jacobi(p)
    for i,j in combinations(range(4),2):
        assert not jacobi_derivative(parameters[i],parameters[j])
    assert analyze('monopole component at original point',parameters[0],
                   parameters,expected=19,show=show)==(65,19,87,12)
    generic=sum_objects(zip([1,2,3,5],parameters))
    assert analyze('monopole component at rank-eight point',generic,
                   parameters,expected=19,show=show)==(65,19,100,79)
    for name,point,expected in [('original',parameters[0],6),
                                ('rank-eight',generic,8)]:
        c=coordinates(point)
        mixed=[c[10+8*i:18+8*i] for i in range(8)]
        certificate=rank_certificate(mixed)
        assert certificate[0]==expected
        print(f'  {name} mixed tensor rank {expected}; '
              f'nonzero minor mod{PRIME}={certificate[3]}')
    return generic

def resonance_families():
    """Rank-three mixed families from the two conic+line resonances.

    Coordinates of the first factor are (u,v), of the second are (a,b).
    Pi = B + d/du wedge (-u V0 + v V1 + V2),
    B=a(2b-a^2) d/da wedge d/db, V0=lambda*(-a d/da-2b d/db).
    The indicated Z basis is the exact kernel of L_V B + V0 wedge V.
    """
    h=vector_sum([(-1,VY[0]),(-2,VY[1])])
    by={(2,3):add({e:2*c for e,c in cubic_polynomial((1,1),2).items()},
                 cubic_polynomial((3,0),2),-1)}
    cases=[(2,[h,VY[3],VY[6],VY[5],VY[7]],
            [1,2,3,5,7,11,13,17,19,23]),
           (-1,[h,vector_sum([(1,VY[2]),(1,VY[5])]),
                 vector_sum([(-1,VY[6]),(1,VY[4])])],
            [1,2,3,5,7,11])]
    result=[]
    for lam,z,coefficients in cases:
        scale=sum_objects([(1,by),(-lam,wedge(VX[0],h))])
        parameters=[scale]+[wedge(VX[4],v) for v in z]
        parameters += [wedge(VX[2],v) for v in z]
        point=sum_objects(zip([1]+coefficients,parameters))
        result.append((lam,point,parameters))
    return result

def check_resonance_components(show=False):
    expected={2:(64,20,1,25),-1:(68,16,86,67)}
    for lam,point,parameters in resonance_families():
        for p in parameters: assert not jacobi(p)
        for i,j in combinations(range(len(parameters)),2):
            assert not jacobi_derivative(parameters[i],parameters[j])
        assert analyze('conic resonance '+str(lam),point,parameters,
                       expected=expected[lam][1],show=show)==expected[lam]
        c=coordinates(point)
        mixed=[c[10+8*i:18+8*i] for i in range(8)]
        assert rank_certificate(mixed)[0]==3
        print('  mixed tensor rank 3; fixed linear family dimension',len(parameters))

def quadratic_equations():
    """Return the 160 exact sparse homogeneous quadratic Jacobi equations.

    A dictionary key (i,j), i<=j, denotes the coefficient of p_i*p_j.
    No files or caches are required. This routine also verifies that every
    bracket of the 84 global basis elements lies in the stated target.
    """
    equations=[{} for _ in TARGET]
    for i,p in enumerate(BASIS):
        diagonal=coordinates(jacobi(p),TARGET,TKEYS)
        for k,c in enumerate(diagonal):
            if c: equations[k][i,i]=c
        for j in range(i+1,len(BASIS)):
            cross=coordinates(jacobi_derivative(p,BASIS[j]),TARGET,TKEYS)
            for k,c in enumerate(cross):
                if c: equations[k][i,j]=c
    return equations

def main():
    parser=ArgumentParser(); parser.add_argument('--certificates',action='store_true')
    parser.add_argument('--full-model',action='store_true')
    args=parser.parse_args()
    for i,b in enumerate(BASIS):
        c=coordinates(b); assert c==[int(j==i) for j in range(84)]
    for i,b in enumerate(TARGET):
        c=coordinates(b,TARGET,TKEYS); assert c==[int(j==i) for j in range(160)]
    assert analyze('toric',*toric_example(),expected=18,
                   show=args.certificates)==(66,18,79,71)
    cc,tc=conic_examples()
    assert analyze('C x C',*cc,expected=17,
                   show=args.certificates)==(67,17,62,38)
    assert analyze('T x C',*tc,expected=17,
                   show=args.certificates)==(67,17,97,41)
    check_collinear_double(show=args.certificates)
    check_casimir()
    check_monopole_component(show=args.certificates)
    check_resonance_components(show=args.certificates)
    if args.full_model:
        eqs=quadratic_equations()
        assert len(eqs)==160 and all(eqs)
        assert sum(len(q) for q in eqs)==2480
        # Pure-x times mixed variables already span the first target;
        # mixed times pure-y variables span the second. This certifies
        # linear independence of all 160 quadratic equations over Q.
        first=[[q.get((i,j),0) for i in range(10) for j in range(10,74)]
               for q in eqs[:80]]
        second=[[q.get((i,j),0) for i in range(10,74) for j in range(74,84)]
                for q in eqs[80:]]
        assert rank_certificate(first)[0]==rank_certificate(second)[0]==80
        print('full Jacobi model:',len(eqs),'equations,',
              sum(len(q) for q in eqs),'nonzero terms')

if __name__=='__main__': main()
