#!/usr/bin/env python3
"""Exact square-dimensional monomial Zauner action and d=9 sector rank.
Only integer phases and rational cyclotomic arithmetic are used.
"""
import sympy as s,json
from pathlib import Path
from math import gcd

def d9():
 w=s.Symbol('w'); f=w**6+w**3+1
 red=lambda z:s.rem(s.expand(z),f,w)
 wp=[red(w**j) for j in range(9)]
 basis=[(r,a) for r in range(3) for a in range(3)]
 spec={(1,1):(0,7,-1),(2,2):(1,1,-1),(0,2):(2,6,1),(1,0):(2,0,1),(2,1):(2,8,1),(0,1):(3,6,1),(2,0):(3,0,1),(1,2):(3,5,1)}
 U=s.zeros(9)
 for oi,(rp,sp) in enumerate(basis):
  for ii,(r,ss) in enumerate(basis):
   U[oi,ii]=red(sum(wp[(3*t*rp+5*(3*t+sp)**2+(3*t+sp)*(3*u+ss)-3*u*r)%9] for t in range(3) for u in range(3)))/9
 assert sum(1 for x in U if x)!=0
 phases=[]
 for oi,out in enumerate(basis):
  for ii,inp in enumerate(basis):
   if U[oi,ii]:
    if inp not in spec: assert out not in spec;continue
    la,e,sg=spec[inp];la2,e2,sg2=spec[out];assert la==la2
    phases.append(red(U[oi,ii]*wp[(e-e2)%9]*sg*sg2))
 assert len(phases)==8 and all(x==wp[6] for x in phases)
 V=(U*s.invert(wp[6],f,w)).applyfunc(red); V2=(V*V).applyfunc(red)
 assert (V2*V).applyfunc(red)==s.eye(9)
 E=((s.eye(9)+V+V2)/3).applyfunc(red)
 assert (E*E).applyfunc(red)==E
 rank=red(s.trace(E));assert rank==4
 return {'phase':'omega^6','projection_rank':int(rank),'matrix_entries_checked':81,'occupied_coordinates':len(phases),'scope':'R29 published exact d9 witness belongs to maximal eigenspace of centered U=CF. No novel fiducial.'}

def square(m):
 d=m*m;mod=d if d%2 else 2*d; e=m//2 if m%2==0 else 0
 phase=lambda r,a:(r*r+2*r*a)%mod
 nxt=lambda r,a:((-r-a-e)%m,r)
 cycle_phases=set(); fixed=checks=0
 for r in range(m):
  for a in range(m):
   rp,sp=nxt(r,a); assert sp==r
   # Output amplitude after direct finite Fourier character sum and chirp,
   # compare exponent with the proposed phase times phase-basis coordinate.
   for u in range(m):
    j=m*u+r; assert (j*j+2*a*j-(phase(r,a)-2*m*u*rp))%mod==0;checks+=1
   fixed+= (r,a)==(rp,sp)
   pt=(r,a);g=0
   for k in range(3):g+=phase(*pt);pt=nxt(*pt)
   assert pt==(r,a);cycle_phases.add(g%mod)
 assert fixed==gcd(3,m) and len(cycle_phases)==1
 return {'m':m,'d':d,'phase_checks':checks,'fixed_points':fixed,'cycles':(d-fixed)//3,'cube_scalar_exponent':next(iter(cycle_phases))}

if __name__=='__main__':
 a=d9(); cases=[square(m) for m in range(2,17)]
 r={'d9':a,'square_dimension_cases':cases,'square_phase_checks':sum(v['phase_checks'] for v in cases)}
 (Path(__file__).resolve().parent.parent/'certificates/r30_sectors.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2));print('PASS')
