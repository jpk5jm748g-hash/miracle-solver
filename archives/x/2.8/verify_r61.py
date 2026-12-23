#!/usr/bin/env python3
"""R61 independent full physical-clock validation; exact arithmetic for resource/gap ratios.
The finite spectra are diagnostics, not a proof for all T or QMA inputs.
"""
from __future__ import annotations
import json, math
from pathlib import Path
from fractions import Fraction
from functools import reduce
import numpy as np

HERE=Path(__file__).resolve().parent
I2=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],dtype=complex)
Had=np.array([[1,1],[1,-1]],dtype=complex)/math.sqrt(2)
P0=np.diag([1,0]).astype(complex)
def kron(*a): return reduce(np.kron,a)
U1=kron(I2,Had,I2)
Uyes=kron(I2,X,I2)
U2=np.eye(8,dtype=complex)
for i in range(8):
    if (i>>1)&1:
        U2[i,i]=0
        U2[i^1,i]=1
assert np.linalg.norm(U2.conj().T@U2-np.eye(8))<1e-12
assert np.linalg.norm(U1@U2-U2@U1)>0.01
Qbad=np.eye(8)-kron(I2,P0,P0)
Rout=kron(I2,I2,P0)

def gen(T, yes=False):
    """All physical 2^T clock words; no truncation to legal clock."""
    gates=[Uyes if yes else U1,U2]+[np.eye(8)]*(T-2)
    D=2**T
    Hc=np.zeros((D,D),complex)
    Hp=np.zeros((D*8,D*8),complex)
    Hin=np.zeros((D,D),complex)
    Hout=np.zeros((D,D),complex)
    edges=[]
    for c in range(D):
        bits=[(c>>(T-j))&1 for j in range(1,T+1)]
        Hc[c,c]=sum(bits[j]==0 and bits[j+1]==1 for j in range(T-1))
        Hin[c,c]=1-bits[0]
        Hout[c,c]=bits[-1]
    for t in range(1,T+1):
        mask=1<<(T-t)
        for c in range(D):
            bits=[(c>>(T-j))&1 for j in range(1,T+1)]
            left=1 if t==1 else bits[t-2]
            mid=bits[t-1]
            right=0 if t==T else bits[t]
            if left==1 and mid==0 and right==0:
                d=c|mask
                edges.append((t,c,d))
                Hp[8*c:8*c+8,8*c:8*c+8]+=np.eye(8)/2
                Hp[8*d:8*d+8,8*d:8*d+8]+=np.eye(8)/2
                Hp[8*d:8*d+8,8*c:8*c+8]+=-gates[t-1]/2
                Hp[8*c:8*c+8,8*d:8*d+8]+=-gates[t-1].conj().T/2
    Hc=kron(Hc,np.eye(8)); B=kron(Hin,Qbad)+kron(Hout,Rout)
    Hprop=Hp;legal=[sum(1<<(T-j) for j in range(1,t+1)) for t in range(T+1)]
    assert len(set(legal))==T+1
    legal_proj=np.zeros((8*D,8*D),complex)
    for c in legal:legal_proj[8*c:8*c+8,8*c:8*c+8]=np.eye(8)
    assert np.linalg.norm(Hprop@legal_proj-legal_proj@Hprop)<1e-12
    assert np.linalg.norm(B@legal_proj-legal_proj@B)<1e-12
    assert np.linalg.norm(Hc@legal_proj-legal_proj@Hc)<1e-12
    assert np.linalg.norm(Hc@Hprop-Hprop@Hc)<1e-12
    # History partial isometry (all initial work vectors; not just clean witness)
    hist=np.zeros((8*D,8),complex)
    cum=np.eye(8,dtype=complex)
    for t,c in enumerate(legal):
        if t: cum=gates[t-1]@cum
        hist[8*c:8*c+8,:]=cum/math.sqrt(T+1)
    P=hist@hist.conj().T
    assert np.linalg.norm(hist.conj().T@hist-np.eye(8))<1e-12
    assert np.linalg.norm(Hprop@hist)<1e-11
    return Hc,Hprop,B,P,legal_proj,edges

rows=[]
for T in range(2,5):
    Hc,Hp,B,P,L,edges=gen(T)
    D=Hp.shape[0]; b=3; a=2; v=Fraction(1,8*(T+1))
    # Legal spectral gap and illegal penalty
    legal_gap=1-math.cos(math.pi/(T+1))
    eigHpropl=np.linalg.eigvalsh((L@(Hp+100*(np.eye(D)-L))@L+100*(np.eye(D)-L)))
    compressed=np.linalg.eigvalsh((P@B@P)+(np.eye(D)-P)*100)[0]
    assert compressed>=float(v)-1e-10,(T,compressed,v)
    w,Rbasis=np.linalg.eigh(L@B@L+100*(np.eye(D)-L))
    # Build actual kernel inside legal; illegal eigenvalues artificially lifted by 100
    R=Rbasis[:,w<1e-8]@Rbasis[:,w<1e-8].conj().T
    assert np.linalg.norm((L@B@L)@R)<1e-9
    assert np.min(np.linalg.eigvalsh(L@(B-(np.eye(D)-R))@L+100*(np.eye(D)-L)))>-1e-9
    assert np.max(np.linalg.eigvalsh(L@(B-b*(np.eye(D)-R))@L-100*(np.eye(D)-L)))<1e-9
    c=np.linalg.norm(P@R,ord=2)
    assert c <= math.sqrt(1-float(v)/b)+1e-10
    for J in [1,math.ceil((T+1)**2/2),16*b*b*(T+1)**3]:
        H=J*(Hc+Hp)+B
        mine=float(np.linalg.eigvalsh(H)[0]); M=J*(2*T-1)+a+1
        general=float(v)*min(J*legal_gap,1)/(2*b)
        guaranteed=(Fraction(1,8*b*(T+1)**3) if J==1 else
                    Fraction(1,16*b*(T+1)) if J==math.ceil((T+1)**2/2) else Fraction(0,1))
        assert mine>=general-1e-9, (T,J,mine,general)
        if guaranteed:assert mine>=float(guaranteed)-1e-9
        if J==1:
            Hyesc,Hyesp,Byes,_,_,_=gen(T,yes=True)
            ey=float(np.linalg.eigvalsh(Hyesc+Hyesp+Byes)[0]); assert abs(ey)<1e-9
            delta=Fraction(1,16*b*(T+1)**3*M)
        elif J==math.ceil((T+1)**2/2):
            delta=Fraction(1,32*b*(T+1)*M)
        else:delta=None
        if delta:
            eta=delta/64
            assert delta-4*eta==Fraction(15,16)*delta
        rows.append({'T':T,'J':J,'M':M,'physical_qubits':T+3,'full_dimension':D,
                     'propagation_edges_total':len(edges),
                     'NO_full_ground_unscaled':format(mine,'.16f'),
                     'NO_full_ground_normalized':format(mine/M,'.16f'),
                     'NO_angle_bound_unscaled':format(general,'.14f'),
                     'NO_analytic_unscaled':str(guaranteed) if guaranteed else None,
                     'certified_normalized_gap':str(delta) if delta else None,
                     'finite_precision_gap_remaining':str(delta*Fraction(15,16)) if delta else None})

# Exact algebra: 2x2 projection inequality for noncommuting diagonal-rotated projections.
for n in range(1,100):
    x=Fraction(n,101)
    assert x/(1+(1-float(x))**.5)>=float(x)/2-1e-15

res={'version':'R61','status':'PASS',
     'model':'Full physical unary clock with actual illegal configurations; witness+scratch+output work; noncommuting Hadamard and CNOT gates',
     'source_R60':'R60 universal 5-local FK and clean-ancilla history compression',
     'total_finite_full_matrix_models':len(rows), 'tested_T':[2,3,4],
     'exact_resource_comparison_T2':{'R60_J':3888,'R60_M':11667,'R61_unit_J':1,'R61_unit_M':6,
       'R61_balanced_J':5,'R61_balanced_M':18,
       'R61_unit_NO_unscaled_lower':'1/648','R61_unit_YES_unscaled_upper':'1/1296',
       'R61_unit_normalized_promise_gap':'1/7776'},
     'matrices':rows,
     'general_fixed_k_QPCP':'NOT_CLOSED'}
(HERE/'R61_FINITE_CHECKS.json').write_text(json.dumps(res,indent=2)+'\n')
print('R61_PASS',len(rows),'full physical matrices; T2 actual NO J1=',rows[0]['NO_full_ground_unscaled'])
