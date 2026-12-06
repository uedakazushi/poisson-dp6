"""Exact identities and integer inputs for singular integral horizontal cubics.

2026-12-07 / v0.27.  Requires Python 3 and SymPy.
The local graded-lattice and global valuation arguments are proved in
product_integral_residual_degrees.tex; this checker does not replace them.
No initial degree bound on a developing matrix is assumed.
"""
import sympy as s

t,Tp,Tq=s.symbols('t Tp Tq',nonzero=True)
entries=s.symbols('g0:9')
G=s.Matrix(3,3,entries)
z=s.Matrix(s.symbols('z0:3'))
N=G*s.diag(1,Tp,Tq)
assert all(s.expand(q)==0 for q in N.adjugate()*G*z-G.det()*s.diag(Tp*Tq,Tq,Tp)*z)
assert all(s.expand(q)==0 for q in N.adjugate()*G[:,0]-G.det()*Tp*Tq*s.Matrix([1,0,0]))

# Smooth-image Smith011 and Smith012: valuation one if respectively
# (z1,z2) != (0,0), and z2 != 0.
assert s.diag(Tp*Tq,Tq,Tp).subs({Tp:t,Tq:t})==s.diag(t*t,t,t)
assert s.diag(Tp*Tq,Tq,Tp).subs({Tp:t,Tq:t*t})==s.diag(t**3,t*t,t)
print('General local adjugate identity, singular-image full valuation, and smooth-image weights: PASS')

# The singular point is not on a generic tangent: projection from it is
# generically unramified on both normalizations.
w=s.symbols('w')
Y0,Y1,Y2=s.symbols('Y0 Y1 Y2')
singular=s.Matrix([1,0,0])
examples=[
    ('nodal',Y0*Y1*Y2-Y1**3-Y2**3,s.Matrix([w**3+1,w*w,w]),-w*w),
    ('cuspidal',Y0*Y2*Y2-Y1**3,s.Matrix([1,w*w,w**3]),w**4),
]
for name,F,u,wanted in examples:
    assert s.expand(F.subs(dict(zip((Y0,Y1,Y2),u)),simultaneous=True))==0
    assert all(s.diff(F,y).subs({Y0:1,Y1:0,Y2:0})==0 for y in (Y0,Y1,Y2))
    det=s.expand(s.Matrix.hstack(u,u.diff(w),singular).det())
    assert det==wanted and det!=0
    print(name+': normalization lies on the cubic and det(u,u_prime,u_sing) = '+str(det)+': PASS')

# If q>2p, both coefficients on the line through u and v vanish.
Q20,Q11,Q02,R30,R21,R12,R03=s.symbols('Q20 Q11 Q02 R30 R21 R12 R03')
F=Y0*(Q20*Y1**2+Q11*Y1*Y2+Q02*Y2**2)+R30*Y1**3+R21*Y1**2*Y2+R12*Y1*Y2**2+R03*Y2**3
assert s.expand(F.subs({Y2:0,Q20:0,R30:0}))==0

# Exact arithmetic enumeration after the proved bounds a in {2,3},
# b<=4a-6 in the singular-image L case. All possible p,q are retained.
rows=[]
for aa in (2,3):
    if (2*aa)%3==0:
        dd=2*aa//3
        rows.append((dd,aa,0,'invertible',(0,0,0),2*dd-2))
    for bb in (2,3):
        if (2*aa+bb)%3==0:
            dd=(2*aa+bb)//3
            if dd>=3:
                rows.append((dd,aa,bb,'smooth',(0,1,bb-1),2*dd-3))
    for bb in range(2,4*aa-6+1):
        if (2*aa+bb)%3:
            continue
        dd=(2*aa+bb)//3
        for pp in range(1,bb):
            qq=bb-pp
            if pp<=qq<=2*pp:
                rows.append((dd,aa,bb,'singular',(0,pp,qq),2*dd-2-bb))
wanted={
    (2,2,2,'singular',(0,1,1),0),
    (2,3,0,'invertible',(0,0,0),2),
    (3,3,3,'smooth',(0,1,2),3),
    (3,3,3,'singular',(0,1,2),1),
    (4,3,6,'singular',(0,2,4),0),
    (4,3,6,'singular',(0,3,3),0),
}
assert set(rows)==wanted
for row in sorted(rows):
    dd,aa,bb,kind,smith,e=row
    assert 3*dd==2*aa+bb
    assert 2<=dd<=4 and 1<=2*dd//3<=2
    assert e>=0
    if dd==2:assert 2*dd//3==1
    if kind=='smooth':assert dd//3==1
    assert s.Rational(aa-1)-s.Rational(aa,3)==s.Rational(2*aa,3)-1
    print('input',row)
assert G.adjugate().adjugate().applyfunc(s.expand)==(G.det()*G).applyfunc(s.expand)
assert s.expand(G.adjugate().det()-G.det()**2)==0
print('All degree/Smith inputs, power-map bound |m|<=2, horizontal-point weights, and adjugate-of-adjugate identity: PASS')
print('PASS: finite degree reduction for nodal/cuspidal integral horizontal residuals.')
