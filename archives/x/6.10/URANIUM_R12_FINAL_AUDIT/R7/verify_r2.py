#!/usr/bin/env python3
"""Exact rational tests on synthetic abstract operators; no material inputs."""
from fractions import Fraction as Q
from pathlib import Path
import json

def mm(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def scale(a,A):
    return [[a*x for x in row] for row in A]
def kron(A,B):
    return [[a*b for a in row for b in br] for row in A for br in B]
def mv(A,v):
    return [sum(a*b for a,b in zip(row,v)) for row in A]
def sq(v):
    return sum(x*x for x in v)

def main():
    I=[[1,0],[0,1]]
    H=kron([[1,2],[2,4]],I)
    J=kron(I,[[0,-1],[1,0]])
    I4=kron(I,I)
    assert H==list(map(list,zip(*H)))
    assert mm(H,H)==scale(5,H)
    assert mm(J,J)==scale(-1,I4)
    assert mm(list(map(list,zip(*J))),J)==I4
    assert mm(H,J)==mm(J,H)
    trace=sum(H[i][i] for i in range(4))
    assert trace==10
    v=[-2,0,1,0]
    a=Q(1,2)
    assert mv(H,v)==[0]*4
    residual=[x-a*y for x,y in zip(mv(H,v),v)]
    ratio=sq(residual)/sq(v)
    assert ratio==min(a*a,(5-a)**2)==Q(1,4)
    modes=[(Q(n)+Q(1,2))**2 for n in range(-100,101)]
    assert min(modes)==Q(1,4)
    assert modes.count(Q(1,4))==2
    result={'scope':'Synthetic dimensionless operator, not uranium data',
      'arithmetic':'integer and exact rational', 'matrix_identities':'PASS',
      'trace':trace,'eigenvalues_from_polynomial_and_trace':{'0':2,'5':2},
      'residual_ratio_squared':str(ratio),'angular_modes_checked':len(modes),
      'angular_minimum':str(min(modes)), 'all_assertions':'PASS'}
    Path(__file__).with_name('verification_r2.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__': main()
