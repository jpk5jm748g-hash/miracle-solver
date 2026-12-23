#!/usr/bin/env python3
"""R14 Ward identity audit & exact gap-feedback counterexample.
No claim of solved physical superconducting Dyson-phonon-BSE.
Uniform density q=0 with nonzero Matsubara frequency exactly vanishes for
charge-conserving full response; the bare Nambu BCS bubble is positive.
"""
import json,math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parent.parent
DATA=json.loads((ROOT/'results/r09_static_screen.json').read_text())
T=300*8.617333262145e-5;NU=2*math.pi*T;gap=.09352125

def bare_bubble(N):
 q=2*np.pi*np.arange(N)/N
 xi=-1.6*(np.cos(q)[:,None,None]+np.cos(q)[None,:,None]+np.cos(q)[None,None,:])-DATA['mu_eV']
 E=np.hypot(xi,gap)
 integrand=4*gap**2/(E*(NU**2+4*E**2))*np.tanh(E/(2*T))
 return float(integrand.mean())

def direct_matsubara_one_energy(xi=.2,Delta=.1,M=8192):
 wn=np.pi*T*(2*np.arange(-M,M)+1)
 en2=xi*xi+Delta*Delta
 vals_sc=2*(-(wn+NU)*wn+xi*xi-Delta*Delta)/(((wn+NU)**2+en2)*(wn*wn+en2))
 vals_normal=2*(-(wn+NU)*wn+xi*xi)/(((wn+NU)**2+xi*xi)*(wn*wn+xi*xi))
 vals=-T*np.sum(vals_sc-vals_normal)
 E=math.sqrt(en2)
 exact=4*Delta**2/(E*(NU**2+4*E*E))*math.tanh(E/(2*T))
 return {'xi_eV':xi,'Delta_eV':Delta,'fermionic_terms':2*M,'matsubara_value':float(vals),'exact_sum':float(exact),'absolute_difference':abs(float(vals-exact)),'tail_note':'Subtract the exactly vanishing charge-conserving normal q=0 bubble before truncation; the difference converges much faster'}

def feedback(x):
 # 1-pole positive response Delta_chi(x) proportional to 9/(1+4x²)
 K=4*(1+4*x*x)/(10+4*x*x)
 Z=1+K/200
 return K,Z,K-Z*math.hypot(1,x)

def run():
 scales=[24,32,48,64,96,128]
 vals=[{'N':n,'bare_density_bubble_eV_inverse':bare_bubble(n),'required_conserving_chi0_nonzero_nu':0.} for n in scales]
 nodes=[(0.,feedback(0.)[2]),(1.,feedback(1.)[2]),(4.,feedback(4.)[2])]
 assert nodes[0][1]<0<nodes[1][1] and nodes[2][1]<0
 roots=[brentq(lambda z:feedback(z)[2],0,1,xtol=1e-13),brentq(lambda z:feedback(z)[2],1,4,xtol=1e-13)]
 return {'temperature_K':300.,'gap_BCS_comparator_eV':gap,'first_boson_frequency_eV':NU,'bare_bubble':vals,
         'exact_conserved_uniform_density_response_at_nonzero_frequency':0.,
         'matsubara_crosscheck':direct_matsubara_one_energy(),
         'toy_positive_spectral_screening':'D(x)=1/[1+9/(1+4x^2)], K(x)=4D(x), Z(x)=1+K(x)/200, x=Phi/(positive energy scale); NOT derived from the R09 electron-ion band',
         'toy_normal_linear_eigenvalue':feedback(0.)[0]/feedback(0.)[1],
         'toy_test_signs':[{'x':x,'K_minus_Zsqrt':v} for x,v in nodes],
         'toy_disconnected_positive_roots':roots,
         'status':'Ward necessity exact for number-conserving Hamiltonian; scalar feedback counterexample exact algebraic construction; no R13 fully conserving material fixed point'}
if __name__=='__main__':
 res=run();(ROOT/'results/r14_ward_feedback.json').write_text(json.dumps(res,indent=2))
 print(json.dumps(res,indent=2))
