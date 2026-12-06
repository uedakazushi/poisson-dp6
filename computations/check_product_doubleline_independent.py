#!/usr/bin/env python3
"""Uniform residue spectrum check in the double-line leading reduction."""
import json
import sympy as s

def unit(i, j):
    m=s.zeros(3);m[i,j]=1;return m

I=s.eye(3)
basis=[unit(1,1)-I/3,unit(2,2)-I/3,unit(1,0),unit(2,0),
       unit(1,2),unit(2,1),-unit(0,1),-unit(0,2)]

def coordinates(m):
    return [m[1,1]-m[0,0],m[2,2]-m[0,0],m[1,0],m[2,0],
            m[1,2],m[2,1],-m[0,1],-m[0,2]]

Y=s.diag(s.Rational(-4,3),s.Rational(2,3),s.Rational(2,3))
ad=s.Matrix.hstack(*(s.Matrix(coordinates(Y*b-b*Y)) for b in basis))
assert ad.eigenvals()=={s.Integer(0):4,s.Integer(-2):2,s.Integer(2):2}
assert (ad+s.eye(8)).det()==9
print(json.dumps({'ad_Y_spectrum':{'0':4,'-2':2,'2':2},
                  'det_ad_Y_plus_identity':9,
                  'result':'all exact checks passed'},indent=2))
