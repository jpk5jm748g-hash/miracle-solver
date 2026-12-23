#!/usr/bin/env python3
"""Independent product-Gaussian cross-check and parity-resolved response tests."""
from ecg import *
import ast
# Reuse only the two pure analytic integral definitions in archived V1 code.
source=ast.parse((ROOT/'code/run.py').read_text()); nodes=[n for n in source.body if isinstance(n,ast.FunctionDef) and n.name in ('boys','integrals')]; ns={'np':np,'erf':erf}; exec(compile(ast.Module(body=nodes,type_ignores=[]),'v1_integrals','exec'),ns)
rng=np.random.default_rng(410); errs=[]
for _ in range(40):
 a=np.exp(rng.uniform(-1.5,2,4)); z=rng.uniform(-1,1,4); S,h,g=ns['integrals'](a,z,[(-R0/2,1),(R0/2,1)]); ss=S[0,2]*S[1,3]; hh=h[0,2]*S[1,3]+h[1,3]*S[0,2]+g[0,2,1,3]+ss/R0
 A=np.diag(a[:2]); C=np.diag(a[2:]); s,he,_=prim(A,a[:2]*z[:2],C,a[2:]*z[2:],R0); errs.append([abs(s-ss),abs(he-hh)])
assert np.max(errs)<2e-12
p=np.loadtxt(D/'ecg_basis.csv',delimiter=',',skiprows=1); rows=[]; fields=[]
for n in [96,128,160,192]:
 q=p[:n]; E,C,diag=ritz(q,R0); ss,_,_=raw(q,q,R0,-1,pairwise=True); po=q[ss>1e-10]; eo,co,od=ritz(po,R0,-1); _,_,Z=raw(q,po,R0,-1); _,_,Zeven=raw(q,q,R0,1); qinv=q.copy();qinv[:,3:]*=-1; _,_,Zinv=raw(qinv,q,R0,1); Zeven=(Zeven+Zinv)/2; d=C.T@Z@co; alpha=2*np.sum(d[0]**2/(eo-E[0])); rows.append({'N':n,'alpha':float(alpha),'even_dipole_max':float(np.max(abs(Zeven))),'even_rank':diag['rank'],'odd_rank':od['rank']})
 if n==192:
  Dm=np.block([[np.zeros((len(E),len(E))),d],[d.T,np.zeros((len(eo),len(eo)))] ]); H=np.diag(np.r_[E,eo]);
  for F0 in [.001,.0005,.00025]:
   ep=la.eigh(H+F0*Dm,subset_by_index=[0,0],eigvals_only=True)[0];em=la.eigh(H-F0*Dm,subset_by_index=[0,0],eigvals_only=True)[0];fields.append({'field_au':F0,'curvature_alpha':float(-(ep+em-2*E[0])/F0**2),'inversion_energy_difference':float(abs(ep-em))})
assert max(r['even_dipole_max'] for r in rows)<1e-13; assert abs(fields[-1]['curvature_alpha']-rows[-1]['alpha'])<1e-4
out={'product_overlap_max_error':float(np.max(errs,axis=0)[0]),'product_hamiltonian_max_error_Eh':float(np.max(errs,axis=0)[1]),'response_convergence':rows,'finite_field_curvature':fields,'status':'PASS (floating point cross-check, not rigorous enclosure)'};(D/'ecg_checks.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
