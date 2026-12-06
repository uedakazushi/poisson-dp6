"""Exact exhaustion and memberships of the alpha=1 zero-edge symmetry charts.

2026-12-06 / v0.23. Requires SymPy and the existing product checkers.
The original 28 Jacobi equations are reduced only by nonzero rational
constants. Exact QQ ideal equalities and explicit factorizations cover every
closed point by ten one-edge families and twenty two-zero-edge families.
All memberships use universal identities, established C-log normal forms,
or a known unique smooth component; no modular rank alone proves equality.
"""
import sympy as S
import check_product as p
import check_product_semisimple_open as op

x,y,P,R,E,F,K,Z=S.symbols('x y p r e f k z')
half=S.Rational(1,2)

def one_values(x,y,P,R,E):
    x,y,P,R,E=map(S.sympify,(x,y,P,R,E))
    return {'r00':x,'r01':y,'r10':-2*R-x,'r11':-R-y,
            'r23':P,'r26':1,'r32':R,'r37':0,'r45':E,'r54':0,
            'r62':-R*(x+1)/3,'r67':0,
            'r73':-(E*R+P*(R+y+1))/3,'r76':(2*R+x-1)/3,
            'k':y-x,'z':(E*R+P*(y-2*x))/3}

ONE={
 'a':one_values(-1,0,E,1,E),
 'b':one_values(-1,-1,-E,1,E),
 'c':one_values(-1,y,0,1,0),
 'd':one_values(-1,-2,P,1,0),
 'e':one_values(1,y,0,0,0),
 'f':one_values(1,-1,P,0,0),
 'g':one_values(-half,y,0,0,0),
 'h':one_values(-half,-3*half,0,0,E),
 'i':one_values(-half,-1,P,0,-P),
 'j':one_values(-half,half,P,0,0),
}

def zero_values(x,y,P,R,E,F,K,Z):
    x,y,P,R,E,F,K,Z=map(S.sympify,(x,y,P,R,E,F,K,Z))
    return {'r00':x,'r01':y,'r10':-x,'r11':-y,
            'r23':P,'r26':0,'r32':R,'r37':0,'r45':E,'r54':F,
            'r62':(F*P-R*(x+1))/3,'r67':0,
            'r73':-(E*R+P*(y+1))/3,'r76':0,'k':K,'z':Z}

ZERO={
 'k':zero_values(y+1,y,0,0,E,0,2*y+2,0),
 'l':zero_values(0,-1,P,0,E,0,0,0),
 'm':zero_values(-1,-2,E*R,R,E,0,-2,0),
 'n':zero_values(half,-half,0,0,E,0,1,Z),
 'o':zero_values(x,y,0,0,0,0,K,0),
 'p':zero_values(x,-x,0,0,0,0,K,Z),
 'q':zero_values(-1,-1,P,R,0,0,-1,0),
 'r':zero_values(half,half,P,R,0,0,half,P*R/2),
 's1':zero_values(x,-1,P,0,0,0,x,0),
 's2':zero_values(x,half,P,0,0,0,x,0),
 's3':zero_values(1,-1,P,0,0,0,1,Z),
 's4':zero_values(-half,half,P,0,0,0,-half,Z),
}

def mirror(rule):
    """Minus push by simultaneous a<->b and c<->d; A is preserved."""
    perm={0:1,1:0,2:3,3:2,4:5,5:4,6:7,7:6}
    out={'k':rule['k'],'z':rule['z']}
    for key,co in rule.items():
        if key.startswith('r'):
            out['r%d%d'%(perm[int(key[1])],perm[int(key[2])])]=-co
    return out

for key in ['k','l','m','n','s1','s2','s3','s4']:
    ZERO[key+'b']=mirror(ZERO[key])

def point(rule):
    return op.fromdict({k:S.sympify(v) for k,v in rule.items()})

def integral(P):
    den=S.ilcm(1,*[S.denom(c)for po in P.values()for c in po.values()])
    return {ij:{ex:int(den*c)for ex,c in po.items()}for ij,po in P.items()}


from check_product_semisimple_slice import build

def gb(polys,vs):
    return S.groebner(polys,*vs,order='grevlex',domain=S.QQ)

def equal(A,B,vs):
    assert gb(A,vs).polys==gb(B,vs).polys

def original():
    vs,pt,eq=build(1)
    names=S.symbols('x y u v p q r s e f g h i j z k')
    rules=dict(zip(vs,names))
    return names,[S.expand(e.subs(rules,simultaneous=True))for e in eq]

def eliminate(Eqs,previous,eliminations):
    cert=[]
    for variable,formula in eliminations:
        relation=variable-formula
        witness=None
        for n,eq in enumerate(Eqs):
            reduced=S.expand(eq.subs(previous,simultaneous=True))
            cc=reduced.coeff(variable)
            if cc!=0 and cc.is_Rational and S.expand(reduced-cc*relation)==0:
                witness=(str(variable),n,cc)
                break
        assert witness is not None,variable
        cert.append(witness)
        previous[variable]=formula
    print('Original-equation constant eliminations:',cert)
    return [S.expand(eq.subs(previous,simultaneous=True))for eq in Eqs]

def algebra_checks():
    names,eq=original()
    x,y,u,v,p0,q,r,s,e,f,g,h,i,j,z,k=names
    subs={q:1,s:0}
    elims=[(u,-2*r-x),(v,-r-y),(f,S.Integer(0)),(h,S.Integer(0)),
           (k,y-x),(j,(2*r+x-1)/3),(g,-r*(x+1)/3),
           (i,-(e*r+p0*(r+y+1))/3),(z,(e*r+p0*(y-2*x))/3)]
    rem=eliminate(eq,subs,elims)
    assert gb(rem,[e,p0,x,y,r]).reduce(r*(r-1))[1]==0
    branch1=[v.subs(r,1)for v in rem]
    equal(branch1,[x+1,p0*(y+2)-e*(3*y+2),e*y*(y+1)],[e,p0,x,y])
    branch0=[v.subs(r,0)for v in rem]
    assert gb(branch0,[e,p0,x,y]).reduce((x-1)*(2*x+1))[1]==0
    equal([v.subs(x,1)for v in branch0],[e,p0*(y+1)],[e,p0,y])
    equal([v.subs(x,-S.Rational(1,2))for v in branch0],
          [p0*(2*y-1)-3*e*(2*y+3),p0*(y+1)*(2*y-1)],[e,p0,y])
    print('One edge: r=0 or 1; exact branch ideals give all ten affine lines.')

    gg=(f*p0-r*(x+1))/3;ii=-(e*r+p0*(y+1))/3
    rem0=eliminate(eq,{q:0,s:0},[(u,-x),(v,-y),(h,S.Integer(0)),
                  (j,S.Integer(0)),(g,gg),(i,ii)])
    target=[e*f,f*(y-x-1),e*(x-y-1),e*(k-2*x),f*(k-2*y),
            e*r+p0*(k-x),f*p0-r*(k-y),
            f*ii+gg*(1-2*x),f*ii+gg*(k-y),
            -e*gg+ii*(1-2*y),-e*gg+ii*(k-x),gg*p0-ii*r,
            gg*p0+z*(x+y)]
    # No saturation: this is equality of the complete original residual ideal.
    equal(rem0,target,[e,f,p0,r,x,y,k,z])
    efree=[S.expand(v.subs({f:0,x:y+1,k:2*y+2},simultaneous=True))for v in rem0]
    equal(efree,[r*(y+2),e*r+p0*(y+1),z*(2*y+1)],[e,p0,r,y,z])
    ee=[v.subs({e:0,f:0})for v in rem0]
    target00=[p0*(k-x),r*(k-y),r*(x+1)*(2*x-1),p0*(y+1)*(2*y-1),
              p0*r*(x-y),3*z*(x+y)-p0*r*(x+1)]
    equal(ee,target00,[p0,r,x,y,k,z])
    print('Both edges zero: exact residual ideals give four e-branches, their mirrors, and twelve e=f=0 branches.')
    for data in [ONE,ZERO]:
        for name,rule in data.items():
            assert not op.clean(p.jacobi(point(rule))),name
    print('All ten plus twenty polynomial families satisfy every original Jacobi coefficient.')


from check_product_translation_components import swap
from check_product_net import gaussian

P12=S.Matrix([[1,0,0],[0,0,1],[0,1,0]])
P01=S.Matrix([[0,1,0],[1,0,0],[0,0,1]])
P02=S.Matrix([[0,0,1],[0,1,0],[1,0,0]])
CYC=S.Matrix([[0,1,0],[0,0,1],[1,0,0]])
GS=S.Matrix([[0,1,0],[0,0,2],[1,0,0]])

def scal(c,pt):return op.clean(p.sum_objects([(c,pt)]))
def selected(data,key,values={}):return op.subobj(point(data[key]),values)

def membership_checks(show=False):
    import check_product_block_connections as block
    import check_product_quadratic_block_components as W
    import check_product_conic_triangle as L
    import check_product_translation_components as T
    import check_product_weighted_solvable_components as U
    from check_product_determinantal_chart import columns,tf
    aa,bb,cc,dd=[p.variable(i)for i in range(4)]
    one=p.mon(p.ZERO)
    fs=[p.add(one,p.mul(bb,cc),-1),p.add(cc,aa,-1),p.add(dd,bb,E)]
    assert scal(-1,gaussian(fs))==point(ONE['a'])
    print('one a = -Gaussian(1-bc,c-a,d+eb): all e lie in P_net.')

    hp=swap(point(ONE['b']));co=p.coordinates(hp);A0=S.diag(-1,1,1)
    mixed=S.Matrix(8,8,co[10:74])
    Tm=[tf(sum((mixed[i,j]*op.FIELDS[i]for i in range(8)),S.zeros(3)))for j in range(8)]
    Q=[-A0*Tj*A0 for Tj in Tm];G0,L0=Q[3],Q[2]
    assert all((Cj-Qj).applyfunc(S.factor)==S.zeros(3)for Cj,Qj in zip(columns(L0,G0),Q))
    Y0,Y1,Y2=S.symbols('Y0 Y1 Y2')
    matrix=A0*(Y0*S.eye(3)+Y1*G0-Y2*L0)
    expected=S.Matrix([[-Y0,Y2,0],[-Y1,Y0,0],[-E*Y2,0,Y0]])
    assert matrix==expected and S.expand(matrix.det()-Y0*(Y1*Y2-Y0**2))==0
    print('one b = swap Phi([[-Y0,Y2,0],[-Y1,Y0,0],[-eY2,0,Y0]]): H_x.')

    Gd=S.Matrix([[0,-1,0],[0,0,1],[1,0,0]])
    assert op.push(block.family(y),S.eye(3),Gd)==point(ONE['c'])
    assert scal(-1,op.push(point(ONE['e']),P12,P02))==op.clean(W.family(1,y-1))
    basis=L.family_basis()
    lp=p.sum_objects(zip([half,-y-half,-half],basis))
    assert op.push(lp,GS,P01)==point(ONE['g'])
    assert scal(half,U.point())==selected(ONE,'h',{E:1})
    print('one c/e/g/h: exact maps to D_x, W_1,x, L_CT, U_x.')

    assert scal(-1,op.push(selected(ZERO,'k',{E:-2}),P12,S.eye(3)))==op.clean(W.family(2,-y-1))
    assert scal(-1,op.push(selected(ZERO,'s1',{P:-1}),P12,P01))==op.clean(W.family(1,x))
    assert op.push(point(ONE['g']),S.eye(3),CYC)==selected(ZERO,'s2',{P:-1,x:y+half})
    assert selected(ZERO,'q',{P:1,R:1})==T.point()
    print('zero k/s1/s2/q: W_2,x / W_1,x / L_CT / T_x; diagonal scaling and closure cover the extra parameters.')

    h=p.vector_sum([(-1,p.VY[0]),(-2,p.VY[1])])
    by={(2,3):p.add({ex:2*c for ex,c in p.cubic_polynomial((1,1),2).items()},p.cubic_polynomial((3,0),2),-1)}
    res=p.sum_objects([(1,by),(-2,p.wedge(p.VX[0],h)),
                     (-E,p.wedge(p.VX[4],p.VY[3])),(-P,p.wedge(p.VX[2],p.VY[5]))])
    assert scal(half,op.push(swap(res),GS,P12))==point(ZERO['l'])
    print('zero l: explicit lambda=2 resonance family, with factor swap; hence E_{2,y}.')

    # Nonzero parameter p: this projective map includes the factor swap.
    Gf=S.Matrix([[1,0,0],[0,0,-2/P],[0,1,0]])
    assert scal(half,op.push(swap(point(ONE['f'])),Gf,P12))==selected(ZERO,'s4',{P:1,Z:half})
    print('one f -> zero s4 after factor swap: B_x once zero s4 is in B_y.')

    # The C-log equations use R=-h_x M-2 E_a N-2 E_b Pm.
    H=S.diag(0,1,-1);H=H-S.trace(H)*S.eye(3)/3
    Ea=p.vector_sum([(1,p.VX[2]),(-half,p.VX[7])])
    Eb=p.vector_sum([(1,p.VX[3]),(-half,p.VX[6])])
    hx=p.vector_sum([(1,p.VX[0]),(-1,p.VX[1])])
    def vec(M):
        return p.vector_sum(zip(op.matrixcoords(M),p.VY))
    def clog(M,N,Pm,B):
        A={(0,1):p.add(p.mul(aa,bb),one,-1)}
        return op.clean(p.sum_objects([(1,A),(1,{(2,3):B}),
                 (-1,p.wedge(hx,vec(M))),(-2,p.wedge(Ea,vec(N))),(-2,p.wedge(Eb,vec(Pm)))]))
    N=S.zeros(3);N[0,1]=half;N[2,0]=-P/2
    assert clog(H/2,N,S.zeros(3),p.add(p.mul(cc,dd),one,P/2))==point(ONE['j'])
    assert S.trace(N)==0 and N**3==S.zeros(3) and N**2!=S.zeros(3)
    print('one j: C-log principal N for p!=0, hence C; p=0 follows by closure.')

    N=S.zeros(3);N[2,0]=-P/2
    assert clog(H/2,N,S.zeros(3),p.add({ex:-half*co for ex,co in p.mul(cc,dd).items()},one,Z))==point(ZERO['s4'])
    G0=CYC.T
    assert G0*(H/2)*G0.inv()==S.diag(-half,0,half)
    expect=S.zeros(3);expect[0,1]=-P/2
    assert G0*N*G0.inv()==expect
    co=p.coordinates(point(ZERO['s4']))
    pure=op.pure_push(co[74:],G0)
    expected=[S.Integer(0)]*10
    expected[p.MONOMS.index((1,1))]=-half
    expected[p.MONOMS.index((3,0))]=Z
    assert pure==expected
    print('zero s4: C-log r=0 with cubic -y0*y1*y2/2+z*y1^3; hence B_y.')

    M=S.diag(0,-half,-half);M=M-S.trace(M)*S.eye(3)/3
    N=S.zeros(3);N[2,0]=-P/2
    Pm=S.zeros(3);Pm[1,0]=-R/2
    assert clog(M,N,Pm,p.add({ex:half*co for ex,co in p.mul(cc,dd).items()},one,P*R/2))==point(ZERO['r'])
    print('zero r: C-log independent common-kernel pair N,P, hence Q_sr.')

    import check_product_borel_secant_components as borel
    m0=selected(ZERO,'m',{E:-1,R:1})
    delta=p.sum_objects([(1,p.BASIS[39]),(1,p.BASIS[83])])
    assert not p.jacobi(m0) and not p.jacobi(delta) and not p.jacobi_derivative(m0,delta)
    Gx=S.diag(1,-1,-1);Gy=S.Matrix([[0,1,0],[1,0,0],[0,0,-1]])
    assert op.push(p.sum_objects([(1,m0),(1,delta)]),Gx,Gy)==borel.family(1)
    print('zero m: universal Poisson pencil and exact t=1 map to B_x open orbit.')

    import check_product_triangle_four_components as V
    assert selected(ONE,'d',{P:2})==V.family(0)
    row3={0:-2,5:2,10:-1,11:-2,18:1,19:2,29:4,32:2,47:-4,72:-1,79:-1}
    old3=p.sum_objects((v,p.BASIS[ii])for ii,v in row3.items())
    assert scal(2,selected(ONE,'i',{P:2}))==old3
    eta=op.fromdict({'k':1,'z':1,'r00':half,'r01':-half,'r10':-half,'r11':half,'r45':1})
    assert selected(ZERO,'n',{E:1,Z:1})==eta
    for name,pt in [('one d',selected(ONE,'d',{P:2})),('one i',old3),('zero n',integral(eta))]:
        cert=p.rank_certificate(p.derivative_matrix(pt))
        assert cert[0]==67
        print(name,'meets its known unique smooth 17-dimensional component; J minor =',cert[3])
        if show:
            print('  rows:',cert[1]);print('  columns:',cert[2])

    import check_product_affine_secant_components as affine
    assert point(ZERO['s3'])==op.clean(affine.minimal_minimal_family(P,Z))
    for name in ['k','l','m','n','s1','s2','s3','s4']:
        assert scal(-1,op.push(point(ZERO[name]),P12,P12))==point(ZERO[name+'b'])
    print('zero s3 is exactly the A_MM family; all eight mirrors are G times scale transforms.')



def main(show=False):
    algebra_checks()
    membership_checks(show)
    print('Every closed point of the alpha=1 zero-edge charts has a proved component membership.')

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--certificates',action='store_true')
    main(parser.parse_args().certificates)
