#!/usr/bin/env python3
"""Interval enclosure of the nominal linear Gaussian model via mpmath.iv.
Decimal inputs are taken as exact model definitions. This is not hardware uncertainty.
"""
from pathlib import Path
import json
from mpmath import iv
iv.dps=55
I=iv.mpf
z=I(0); o=I(1)
# Normalize the drift by mechanical angular frequency; improves pivot conditioning.
Om=2*iv.pi*I('100000'); k=I('0.2'); g=I('0.02'); ga=I('0.00001')/Om
Delta=-iv.sqrt(1+(k/2)**2)
hbar=I('1.054571817e-34'); kB=I('1.380649e-23'); T=I('300')
m=4*iv.pi/3*I('50e-9')**3*2200
nth=1/(iv.exp(hbar*Om/(kB*T))-1)
q=2*iv.pi*hbar/I('1064e-9'); Dp=I('1e5')*q*q/6
h=Dp/(m*hbar*Om)
# Routh-Hurwitz coefficients of dimensionless quartic.
u=k*k/4+Delta*Delta; v=ga*ga/4+1
a1=k+ga; a2=u+v+k*ga; a3=k*v+ga*u; a4=u*v+4*Delta*g*g
rh2=a1*a2-a3; rh3=a1*a2*a3-a3*a3-a1*a1*a4
assert all(x.a>0 for x in [a1,a2,a3,a4,rh2,rh3])
A=[[-k/2,-Delta,z,z],[Delta,-k/2,2*g,z],[z,z,-ga/2,o],[2*g,z,-o,-ga/2]]
D=[k/2,k/2,ga*(nth+I('.5')),ga*(nth+I('.5'))+2*h/Om]
# Interval Gaussian elimination, excluding zero at each pivot. Dependency
# broadens intervals, but cannot remove the true solution of a point matrix
# contained in the input intervals. Every row operation is valid for it.
N=16; M=[[z for j in range(N+1)] for i in range(N)]
for i in range(4):
 for j in range(4):
  r=4*i+j
  for l in range(4):
   M[r][4*l+j]=M[r][4*l+j]+A[i][l]
   M[r][4*i+l]=M[r][4*i+l]+A[j][l]
  M[r][-1]=-D[i] if i==j else z

def lower_abs(x):
 if x.a>0: return float(x.a)
 if x.b<0: return -float(x.b)
 return 0.
for j in range(N):
 r=max(range(j,N),key=lambda i:lower_abs(M[i][j]))
 M[j],M[r]=M[r],M[j]
 assert M[j][j].a>0 or M[j][j].b<0, (j,M[j][j])
 for i in range(j+1,N):
  ratio=M[i][j]/M[j][j]
  for l in range(j+1,N+1):M[i][l]=M[i][l]-ratio*M[j][l]
  M[i][j]=z
x=[z]*N
for j in reversed(range(N)):
 x[j]=(M[j][-1]-sum((M[j][l]*x[l] for l in range(j+1,N)),z))/M[j][j]
occ=(x[10]+x[15]-1)/2
purity=1/(2*iv.sqrt(x[10]*x[15]-x[11]*x[14]))
assert occ.a>I('.13265015') and occ.b<I('.13265016')
assert purity.a>I('.79032652') and purity.b<I('.79032653')
# Analytic optical floor enclosure and exact sign certificate.
floor=(iv.sqrt(1+(k/2)**2)-1)/2
assert floor.a>I('.00249378105') and floor.b<I('.00249378107')
# Enclosures printed at working precision. Coarse decimal bounds above are
# directly compared within interval arithmetic, not by rounded floats.
result={name:str(val) for name,val in [('a1',a1),('a2',a2),('a3',a3),('a4',a4),('RH2',rh2),('RH3',rh3),('occupation',occ),('purity',purity),('sideband_floor',floor)]}
result.update({'precision_decimal_digits':iv.dps,'all_pivots_exclude_zero':True,'all_Routh_Hurwitz_conditions_positive':True,'coarse_occupation_enclosure':['0.13265015','0.13265016'],'coarse_purity_enclosure':['0.79032652','0.79032653']})
Path(__file__).with_name('interval_results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
