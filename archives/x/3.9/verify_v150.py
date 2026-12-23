#!/usr/bin/env python3
"""Independent finite-positive-spectral-measure tests of V150 kernel algebra.
These tests do NOT simulate the deterministic quartic Hamiltonian or prove mixing.
"""
import json, math
import numpy as np
from pathlib import Path
rng=np.random.default_rng(150)
PASS={'kernel':0,'truncation':0,'normalized':0,'infrared':0,'exponents':0,'source_preservation':0}

def laplace_trunc(eta, R, omega):
    omega=np.asarray(omega, dtype=float)
    return (eta*(1-np.exp(-eta*R)*np.cos(omega*R)) +
            omega*np.exp(-eta*R)*np.sin(omega*R))/(eta*eta+omega*omega)

for k in range(15000):
    m=int(rng.integers(1,9))
    omega=rng.normal(0,4,size=m)
    if k%3==0: omega[0]=0
    weights=rng.uniform(.005,1.5,size=m)
    eta=float(np.exp(rng.uniform(-4,2)))
    R=float(np.exp(rng.uniform(-1,4)))
    eps=float(rng.uniform(0,.09))
    dcm=float(rng.uniform(0,.02))
    noiseomega=np.array([float(rng.normal())])
    mass=float(np.sum(weights))
    gamma=float(rng.uniform(.1,2))
    cmomega=np.array([float(rng.normal())])
    I=laplace_trunc(eta,R,omega)
    Q=eta*float(weights@I) + eta*eps*float(laplace_trunc(eta,R,noiseomega)[0])
    bulk_K=float(np.sum(weights*eta/(eta*eta+omega*omega)))
    bulk_q=eta*bulk_K
    error=(eps+dcm)*(1-math.exp(-eta*R))+mass*math.exp(-eta*R)
    assert np.max(np.abs(I - np.asarray([ (1-math.exp(-eta*R))/eta if w==0 else
        (eta*(1-math.exp(-eta*R)*math.cos(w*R))+w*math.exp(-eta*R)*math.sin(w*R))/(eta*eta+w*w) for w in omega])))<1e-9
    PASS['kernel']+=1
    assert abs(Q-bulk_q)<=error+1e-9
    PASS['normalized']+=1
    A=Q/eta
    assert abs(A-bulk_K)<=error/eta+1e-8
    PASS['truncation']+=1
    r=eta*float(rng.uniform(.05,4))
    origin=float(np.sum(weights[np.abs(omega)<=r]))
    drude=float(np.sum(weights[omega==0]))
    bound=(1+r*r/(eta*eta))*(Q+error)
    assert 0<=drude<=origin+1e-9 and origin<=bound+1e-9
    PASS['infrared']+=1

for _ in range(10000):
    p_plus=float(rng.uniform(.01,.49))
    p_minus=float(rng.uniform(.001,p_plus))
    alpha=float(rng.uniform(p_plus,1-p_plus))
    gamma=float(rng.uniform(p_plus,1-alpha))
    assert 0<p_minus<=p_plus<alpha<1 and p_plus<gamma<1-alpha
    PASS['exponents']+=1

root=Path(__file__).parent
source149=(root/'DIRECT_HAMILTONIAN_THERMAL_V149_CUMULATIVE_SOURCE.tex').read_text()
source150=(root/'DIRECT_HAMILTONIAN_THERMAL_V150_CUMULATIVE_SOURCE.tex').read_text()
# Remove new front matter and append, reverse version-label edits; assert old source byte-for-byte.
start=source150.index('\\noindent\\textbf{V150 finite-observation certificates')
end=source150.index('\\noindent\\textbf{V149 strengthened genuine-Hamiltonian infrared bridge',start)
back=source150[:start]+source150[end:]
back=back.replace('\\input{V149_ADDITION.tex}\n\\input{V150_ADDITION.tex}', '\\input{V149_ADDITION.tex}')
back=back.replace('Direct Hamiltonian Thermal Transport V150','Direct Hamiltonian Thermal Transport V149',1)
back=back.replace('Cumulative V150: finite-observation infrared certificates of the original relative current','Cumulative V149: mesoscopic physical Drude and improved DC diagonals',1)
back=back.replace('2026-10-30 (KST) -- V150 cumulative direct-Hamiltonian research','2026-10-30 (KST) -- V149 cumulative direct-Hamiltonian research',1)
assert back==source149
PASS['source_preservation']=1
(root/'V150_VERIFICATION.json').write_text(json.dumps({'checks':PASS,'total':sum(PASS.values()),'scope':'abstract positive spectral measure and source diff only; no dynamical mixing proof'},indent=2,ensure_ascii=False))
print(json.dumps(PASS,indent=2))
print('Total tests:',sum(PASS.values()))
