#!/usr/bin/env python3
"""Target-directed local audit of the cumulative deterministic heat-transport manuscript.
Not a simulation, mixing theorem, independent certification of every analytic proof,
or a demonstration that the fixed-g thermal transport endpoints are closed.
"""
from pathlib import Path
import re, json, hashlib, math
from scipy.integrate import quad

root=Path(__file__).resolve().parent
s=(root/'DIRECT_HAMILTONIAN_THERMAL_V162_CUMULATIVE_SOURCE.tex').read_text()
inputs=re.findall(r'\\input\{([^}]+)\}',s)
combined=s+'\n'+'\n'.join((root/n).read_text() for n in inputs)
labels=re.findall(r'\\label\{([^}]+)\}', combined)
refs=re.findall(r'\\(?:ref|eqref|autoref|pageref|cref)\{([^}]+)\}', combined)
assert len(set(labels))==len(labels),'duplicate labels'
assert set(refs)<=set(labels),'unresolved references'
assert len(inputs)==43

for n in range(152,162):
 status=(root/f'STATUS_V{n}.csv').read_text().upper()
 for goal in ('DRUDE','DC','FOURIER'):
  assert goal in status
 assert status.count('NOT_CLOSED')>=3

# Abstract positive-spectrum counter-witness. This is NOT a quartic Hamiltonian spectrum.
D,d,sigma,wstar=0.12,0.25,1.,1.4
p=math.erfc(wstar/(sigma*math.sqrt(2)))
a=d/p
assert p>0 and a>0
assert abs(a*p-d)<1e-12

# Positive Gaussian component with strictly positive Gram matrix via its density.
# A compact causal bump has Fourier multipliers shrinking away from zero;
# numerical values check only this illustrative witness, not the general proof.
import numpy as np
from scipy.integrate import simpson
Z=quad(lambda u:math.exp(-1/(1-4*u*u)),-.5,.5,epsabs=1e-12)[0]
us=np.linspace(-.4999,.4999,2001)
ph=np.exp(-1/(1-4*us*us))/Z
wgrid=np.linspace(-8,8,4001)
psi=np.exp(-wgrid*wgrid/2)/math.sqrt(2*math.pi)
vals=[]
for R in (2,8,32):
 hat=np.array([simpson(ph*np.cos(R*w*us),x=us) for w in wgrid])
 Xi=D + a*simpson(hat*hat*psi,x=wgrid)
 vals.append(Xi)
assert vals[0]>vals[1]>vals[2]>D
for eta in (.3,.1,.02):
 K=D/eta + a*quad(lambda w:2*eta/(eta*eta+w*w)*math.exp(-w*w/2)/math.sqrt(2*math.pi),0,10,epsabs=1e-10)[0]
 assert K>=D/eta

result={
 'verdict':{'global_fixed_g_drude_zero':'NOT_CLOSED','global_positive_finite_DC':'NOT_CLOSED','global_nonlinear_3D_Fourier':'NOT_CLOSED'},
 'scope':'Full manuscript target-interface references and all available late-version status ledgers; not independent reproof of historical lemmas',
 'source_scans':{'total_input_additions':len(inputs),'unique_labels':len(labels),'references':len(refs),'unresolved':0,'duplicate_labels':0},
 'spectral_counter_witness':{'kind':'ABSTRACT_POSITIVE_MEASURE_NOT_HAMILTONIAN','Drude_atom_D':D,'offzero_mass_at_wstar':d,'m_total':D+a,'filtered_variance_examples':dict(zip(('R2','R8','R32'),vals))},
 'missing_interfaces':['lim Xi_TN(N/logN)=0','eta m_g - g^2 A_G,g(eta) = L eta^2+o(eta^2) for some L>0','nonstationary N^2 weak local current replacement and energy-field identification'],
 'note':'Spectral counter-witness proves only nonimplication of the abstract spectral premises.'}
(root/'V162_VERIFICATION.json').write_text(json.dumps(result,indent=2,ensure_ascii=False))
print(json.dumps(result,indent=2,ensure_ascii=False))
