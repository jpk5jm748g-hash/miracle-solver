#!/usr/bin/env python3
"""Exchange-sector weighted residual bound; rational continuum moments."""
import json
from pathlib import Path
from fractions import Fraction as F
import helium_r04 as r
import hylleraas_cert as h
from observables_r03 import outward
from response_r05 import w,u,r1,r2,s,m,plus,invI

def run():
 a=json.loads(Path('he_r04_30_1_finite.json').read_text());e=F(a['rayleigh']);beta=F(-2071,1000);gap=beta-e;V=F(a['variance_upper']);z=F(a['zeta']);M=F(a['mass']);r.r3.configure(z)
 f={tuple(k):F(c) for k,c in zip(a['exponents'],a['coefficients']) if c};den=h.I(m(r.pmul(f,f),w));q=plus((r.hnum_dict(f,z,M),1),(m(f,w),-e));q2=r.pmul(q,q)
 var=invI(q2)[1]/den;assert var>=0
 # Both residual and historical variance upper are rigorous, so use the smaller.
 V=min(V,var);weighted={}
 for name,p in [('pair',u),('nuclear1',r1),('nuclear2',r2),('sum',s)]:
  weighted[name]=invI(m(q2,m(p,p)))[1]/den
  print(name,float(weighted[name]),'ratio',float(weighted[name]/V),flush=True)
 # On exact complement H-e>=gap; and H-e>=a T - (5/(2(1-a))+e).
 # Their convex combination gives H-e >= c T. Odd Hardy and exchange symmetry
 # give ||f/u||^2 <= (4/9) <T>, ||f/r1||^2<=4<T>.
 pmin=1-V/gap**2;assert pmin>0
 candidates=[('Temple',V/gap,None)]
 for i in range(1,999):
  a0=F(i,1000);c=a0*gap/(beta+F(5,2)/(1-a0));assert c>0
  candidates.extend([('pair',F(4,9)*weighted['pair']/c/pmin,a0),('nuclear',4*weighted['nuclear1']/c/pmin,a0)])
 name,err,a0=min(candidates,key=lambda x:x[1]);print('best',name,float(err),'Temple',float(V/gap),flush=True)
 out={'variance_interval':outward(invI(q2)[0]/den,var),'weighted_ratio':{k:float(v/V) for k,v in weighted.items()},'weighted_norm_squared_upper':{k:str(v) for k,v in weighted.items()},'best_method':name,'a':str(a0),'energy_error_upper':str(err),'energy_interval':outward(e-err,e),'temple_error':str(V/gap)}
 Path('weighted_r07_results.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
