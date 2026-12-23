"""Exact rational evaluation of uniform form-energy cutoff bounds for a
finite interacting quartic oscillator lattice. No continuum spatial limit.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
P=Path(__file__).parent

def sqrt_up(x,scale=10**12):
 n=isqrt(x.numerator*scale*scale//x.denominator)
 return F(n+(n*n*x.denominator<x.numerator*scale*scale),scale)

def bound(n,edges,m2,g,J,E,T,R,K):
 # H= -1/2 Laplacian + m2/2 sum x^2 + g sum x^4 + J/2 sum edge diffs^2
 tail=min(sqrt_up(2*E/m2)/R,sqrt_up(E/g)/R**2)
 grad=sqrt_up(2*E); c=2*sqrt_up(F(n))/R
 # pi > 3, all quantities rounded outwards or exact.
 four=F(2*R,3*(K+1))*(grad+c)
 V=2*m2*n*R**2+16*g*n*R**4+8*J*edges*R**2
 residual=c*grad+F(3*n,R**2)+V*four
 # failure reset probability: 1-||P chi psi||^2 <= tail^2 + four^2
 reset=(tail**2+four**2)/2
 total=tail+four+T*residual+reset
 return {'tail':tail,'fourier_tail':four,'Vmax':V,'residual':residual,'reset':reset,'total':total}
def main():
 n=2;edges=1;m2=F(1);g=F(1,10);J=F(1,4);E=F(3);T=F(1,10);target=F(1,100)
 # Select feasible radius from finite list, minimal Fourier integer cutoff
 # via monotonicity of this sufficient bound at fixed radius.
 rows=[]
 for R in (64,96,128,192,256,384,512,768,1024):
  lo=0;hi=1
  if bound(n,edges,m2,g,J,E,T,R,10**50)['total']>=target:continue
  while bound(n,edges,m2,g,J,E,T,R,hi)['total']>=target:hi*=2
  while lo<hi:
   k=(lo+hi)//2
   if bound(n,edges,m2,g,J,E,T,R,k)['total']<target:hi=k
   else:lo=k+1
  d=(2*lo+1)**n
  vals=bound(n,edges,m2,g,J,E,T,R,lo)
  assert vals['total']<target
  if lo:assert bound(n,edges,m2,g,J,E,T,R,lo-1)['total']>=target
  rows.append({'R':R,'K':lo,'dimension':d,'qubits':(d-1).bit_length(),'total':str(vals['total']),'decimal':float(vals['total'])})
 win=min(rows,key=lambda r:r['dimension']);assert win
 safeK=2*win['K'];safe=bound(n,edges,m2,g,J,E,T,win['R'],safeK); assert safe['total']<F(9,1000)
 out={'with_synthesis_margin':{'R':win['R'],'K':safeK,'qubits':((2*safeK+1)**n-1).bit_length(),'total_exact':str(safe['total']),'decimal':float(safe['total'])},'model':{'n':n,'edges':edges,'m2':str(m2),'g':str(g),'J':str(J),'mean_energy':str(E),'max_time':str(T)},'rows':rows,'winner':win,'ledger':{k:str(v) for k,v in bound(n,edges,m2,g,J,E,T,win['R'],win['K']).items()},'scope':'explicit sufficient uniform energy-class certificate, not simulation of the enormous matrix; excludes gate synthesis, hardware and spatial continuum limit'}
 (P/'r04_field.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
if __name__=='__main__':main()
