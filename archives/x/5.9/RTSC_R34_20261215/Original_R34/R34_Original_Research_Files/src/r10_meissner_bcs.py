#!/usr/bin/env python3
"""Gauge-covariant local s-wave BCS benchmark on R07 tight-binding lattice.
This benchmark does NOT assert that the R09 screened odd-harmonic pairing generates this local gap.
"""
import json,math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
B=Path(__file__).resolve().parent.parent;R=B/'results'
ref=json.loads((R/'r09_static_screen.json').read_text())
mu=float(ref['mu_eV']);hop=.8;KT=300*8.617333262145e-5;bands=3

def run(N=96,Delta=.09352125):
 theta=2*np.pi*np.arange(N)/N; c=np.cos(theta);s=np.sin(theta)
 xi=-2*hop*(c[:,None,None]+c[None,:,None]+c[None,None,:])-mu
 E=np.sqrt(xi*xi+Delta*Delta);x=E/(2*KT)
 J=np.tanh(x)-x/np.cosh(x)**2
 assert J.min()>0
 factor=Delta**2/E**3*J
 coupling_inv=float(np.mean(np.tanh(x)/(2*E)))
 U=1/coupling_inv
 def pairing_susceptibility(TK):
  kbt=TK*8.617333262145e-5
  absxi=np.abs(xi)
  # removable singularity tanh(x/2T)/(2x)->1/(4T)
  return float(np.mean(np.divide(np.tanh(absxi/(2*kbt)),2*absxi,out=np.full_like(absxi,1/(4*kbt)),where=absxi>1e-12)))
 Tc=brentq(lambda temp:pairing_susceptibility(temp)-coupling_inv,300,2000)
 vxt=8*hop*s[:,None,None];vyt=2*hop*s[None,:,None];vzt=2*hop*s[None,None,:]
 df=(1/(4*KT))/np.cosh(xi/(2*KT))**2
 val=[float((bands*np.mean(factor*v*v))) for v in (vxt,vyt,vzt)]
 normal=[float(bands*2*np.mean(df*v*v)) for v in (vxt,vyt,vzt)]
 return {'grid_N':N,'gap_eV':Delta,'onsite_attractive_Hubbard_U_eV':U,'Tc_mean_field_K':Tc,'gap_equation_residual':float(abs(coupling_inv-1/U)),'K300':KT,'mu_eV':mu,'stiffness_coefficients_eV':val,'normal_Drude_coeff_eV':normal,'stiffness_to_Drude':list(np.array(val)/normal),'minimum_integrand_factor':float((factor).min()),'meaning':'Gauge-invariant Peierls phase-twist local s-wave BCS comparator, not screened R09 actual odd channel or measured Meissner response.'}
if __name__=='__main__':
 rows=[run(n) for n in [32,48,64,96,128,160]]
 for r in rows: print(r['grid_N'],r['onsite_attractive_Hubbard_U_eV'],r['Tc_mean_field_K'],r['stiffness_coefficients_eV'],r['stiffness_to_Drude'])
 (R/'r10_meissner_bcs.json').write_text(json.dumps(rows,indent=2))
