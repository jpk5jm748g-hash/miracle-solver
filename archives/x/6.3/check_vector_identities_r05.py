#!/usr/bin/env python3
"""Exact identities for vector and one-electron Laplacian numerator implementations."""
from fractions import Fraction as F
import helium_r04 as r
from response_r05 import Hvec,current,plus,m,w,r1,r2,r12,r1u,r2u,deriv
from vector_tail_r05 import lap1

def swap(p):return {k:v*(-1)**k[2] for k,v in p.items()}
for z in (F(1),F(2)):
 r.r3.configure(z)
 for f in ({(2,1,0):F(3),(0,0,2):F(-7),(1,0,1):F(1)}, {(0,0,0):F(1),(0,1,0):F(1,2)}):
  a,b,c=deriv(f,z)
  Vnum=plus((m({(1,1,0):F(1)},f),-2),(m(r12,f),1))
  Tnum=plus((r.hnum_dict(f,z,None),1),(Vnum,-1))
  assert plus((lap1(f,z),1),(swap(lap1(swap(f),z)),1))==plus((Tnum,-2))
  for M in (None,F(7294)):
   # H(r1 f + r2 g) must transform covariantly under electron exchange.
   g=swap(f);h1,h2=Hvec(f,g,z,M);assert h1==swap(h2)
  j1,j2=current(f,z);k1,k2=current(swap(f),z);assert j1==swap(k2) and j2==swap(k1)
print('4 exact Laplacian-sum identities; 8 vector-H exchange checks; 4 current exchange checks: PASS')
