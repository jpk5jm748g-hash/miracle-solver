#!/usr/bin/env python3
"""Exact-fraction checks and independent small-matrix validation for R48.
This executable is secondary evidence; the statements are proved symbolically
in R48_ADDITION.tex. No assertion of general Quantum PCP hardness is made.
"""
from fractions import Fraction as Q
from itertools import product
import json
import math
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent / 'R48_FINITE_CHECKS.json'

def kron(*terms):
    p = np.array([[1.0]])
    for a in terms:
        p = np.kron(p, a)
    return p

I = np.eye(2)
X = np.array([[0.,1.],[1.,0.]])
Z = np.diag([1.,-1.])
Pf2 = (I-Z)/2
I8 = np.eye(8)
Pflag = kron(I,I,Pf2)
Xflag = kron(I,I,X)
S1 = kron((kron(I,I)-kron(Z,Z))/2, I)
S2 = kron((kron(I,I)-kron(X,X))/2, I)
assert np.linalg.norm(S1@S2-S2@S1) < 1e-12

g1 = Q(1,8).__float__()*I8 + Q(15,32).__float__()*Pflag + Q(1,32).__float__()*S1
g2 = Q(1,8).__float__()*I8 + Q(15,32).__float__()*Pflag + Q(1,32).__float__()*S2 + Q(1,128).__float__()*Xflag
Kavg=(g1+g2)/2
R3=Kavg-Q(3,32).__float__()*I8-Q(15,32).__float__()*Pflag
phi=(np.array([1.,0.,0.,1.])/np.sqrt(2))
V=np.kron(phi[:,None],I)
Flog=Q(15,16).__float__()*Pf2
R4=Q(5,32).__float__()*I+0.5*Flog-V.T@Kavg@V
vals = lambda a: np.linalg.eigvalsh(a)
commnorm=np.linalg.norm(g1@g2-g2@g1)
commf=np.linalg.norm(Kavg@Pflag-Pflag@Kavg)
margin=Q(7,256)
assert vals(g1).min()>0 and vals(g1).max()<1
assert vals(g2).min()>0 and vals(g2).max()<1
assert abs(vals(R3).min()-float(margin))<1e-12
assert abs(vals(R4).min()-float(margin))<1e-12
assert commnorm>0 and commf>0
assert np.linalg.norm(V.T@V-I)<1e-12
fbar=Q(1,256)
e0 = float(Q(1,8)+Q(15,64))-math.sqrt(float(Q(15,64)**2 + fbar*fbar))
assert abs(vals(Kavg).min()-e0)<1e-12

# General local-contrast bound and fraction with exact rational arithmetic.
c=Q(15,32)-Q(1,16)
assert c==Q(13,32)
threshold=c/2
frac=c/(2-c)
assert threshold==Q(13,64) and frac==Q(13,51)

# Full-operator certificate from direct algebra, universally in m.
for m in range(2,1000):
    eb=Q(m//2,128*m)
    assert Q(1,384)<=eb<=Q(1,256)
    assert Q(1,32)-eb>=Q(7,256)

# Triangular direct-clock variational calculation.
clock_checks=[]
for tstar in range(1,102):
    aa=[tstar-t if t<tstar else 0 for t in range(tstar+3)]
    S=sum(a*a for a in aa)
    prop=Q(sum((aa[t+1]-aa[t])**2 for t in range(len(aa)-1)),2*S)
    expected=Q(3,(tstar+1)*(2*tstar+1))
    assert prop==expected
    if tstar in [1,2,3,5,10,100]:
        clock_checks.append({'tstar':tstar,'exact_rayleigh':str(prop)})

# Graph-clock bound from scalar matrix diagonalization.
graph_checks=[]
for T in [4,8,16,24]:
    L=np.zeros((T+1,T+1),float)
    for j in range(T):
        L[j,j]+=0.5
        L[j+1,j+1]+=0.5
        L[j,j+1]-=0.5
        L[j+1,j]-=0.5
    ev=vals(L)
    bound=3*2/(T*(T+2))
    assert ev[1] <= bound+1e-11
    graph_checks.append({'T':T,'lambda2':float(ev[1]),'upper_bound':float(bound)})

# CNOT chain support: a single 1 spreads to all work sites in the interval.
for u,v in [(0,1),(0,5),(2,6),(4,9)]:
    data=[0]*(v+2)
    data[u+1]=1
    for j in range(u+1,v+1):
        data[j+1] ^= data[j]
    assert data.count(1)==v-u+1
    assert all(data[j]==1 for j in range(u+1,v+2))

report={
 'date_kst':'2026-11-11',
 'scope':'R48 finite crosschecks; not a proof of general Quantum PCP',
 'local_contrast': {'mean_lower':'13/32','threshold':'13/64','fraction':'13/51'},
 'topological_flag_small_model':{
   'physical_qubits':3,'logical_qubits':1,
   'term_locality':3,'min_g1':float(vals(g1).min()),'max_g1':float(vals(g1).max()),
   'min_g2':float(vals(g2).min()),'max_g2':float(vals(g2).max()),
   'R3_min':float(vals(R3).min()),'R4_min':float(vals(R4).min()),
   'certified_rational_margin':'7/256',
   'noncommuting_terms_commutator_fro':float(commnorm),
   'full_H_vs_flag_commutator_fro':float(commf),
   'ground_energy_density':float(vals(Kavg).min()),
   'exact_formula_ground_energy_density':'1/8+15/64-sqrt((15/64)^2+(1/256)^2)'
 },
 'uniform_topological_flag_margins_checked':998,
 'clock_ramp_fractions_checked':101,
 'clock_ramp_selected':clock_checks,
 'clock_graph_selected':graph_checks,
 'cnot_intervals_checked':4,
 'status':'ALL_EXACT_AND_FINITE_CHECKS_PASS'
}
OUT.write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(report,indent=2,ensure_ascii=False))
