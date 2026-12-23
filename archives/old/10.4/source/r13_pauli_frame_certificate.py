#!/usr/bin/env python3
"""R13: Gate-independent Pauli frame twirl, Choi-to-diamond, and finite-shot audit.
All parameters are mathematical targets, never laboratory readings.
"""
from pathlib import Path
import json, csv, math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA=ROOT/'data'; FIGS=ROOT/'figures'
DATA.mkdir(exist_ok=True); FIGS.mkdir(exist_ok=True)
I2=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1,-1]).astype(complex)
paulis1=[I2,X,Y,Z]
paulis2=[np.kron(A,B) for A in paulis1 for B in paulis1]
rng=np.random.default_rng(13102026)
checks=0; max_offdiag=0.; max_fdiff=0.; max_pauli_error=0.

def phi(d):
    s=np.zeros(d*d,complex)
    for i in range(d):s[i*d+i]=1/math.sqrt(d)
    return s

def choi(kraus):
    d=kraus[0].shape[1]
    ph=phi(d)
    J=np.zeros((kraus[0].shape[0]*d,)*2,complex)
    for K in kraus:
        z=np.kron(K,np.eye(d))@ph
        J+=np.outer(z,z.conj())
    return J

def frame_twirl(kraus,group):
    # Normalization applies to each Kraus element.
    n=len(group)
    return [P.conj().T@K@P/math.sqrt(n) for P in group for K in kraus]

def random_u(d):
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    Q,R=np.linalg.qr(A)
    p=np.diag(R);return Q@np.diag(p/np.maximum(np.abs(p),1e-30))

def bell_basis(group):
    d=group[0].shape[0];vec=phi(d)
    return np.column_stack([np.kron(P,np.eye(d))@vec for P in group])

for d,group,num in [(2,paulis1,250),(4,paulis2,80)]:
    B=bell_basis(group)
    assert np.max(np.abs(B.conj().T@B-np.eye(d*d)))<2e-14;checks+=1
    for it in range(num):
        ps=rng.dirichlet(np.ones(3))
        ks=[math.sqrt(float(p))*random_u(d) for p in ps]
        # Include nonunital amplitude damping on the first or only qubit.
        if it%3==0:
            a=float(rng.uniform(.005,.22))
            k0=np.array([[1,0],[0,math.sqrt(1-a)]],complex)
            k1=np.array([[0,math.sqrt(a)],[0,0]],complex)
            if d==4: k0,k1=np.kron(k0,I2),np.kron(k1,I2)
            ks=[k0,k1]
        J=choi(ks); Jt=choi(frame_twirl(ks,group))
        assert abs(float(np.trace(J).real)-1)<2e-13
        assert abs(float(np.trace(Jt).real)-1)<2e-13
        f=float(np.real(np.vdot(phi(d),J@phi(d))))
        ft=float(np.real(np.vdot(phi(d),Jt@phi(d))))
        dif=abs(f-ft);max_fdiff=max(max_fdiff,dif)
        assert dif<3e-12,(d,it,dif)
        BJB=B.conj().T@Jt@B
        off=float(np.max(np.abs(BJB-np.diag(np.diag(BJB)))))
        max_offdiag=max(max_offdiag,off)
        assert off<2e-12,(d,it,off)
        probs=np.diag(BJB).real
        assert np.min(probs)>-2e-13
        assert abs(np.sum(probs)-1)<2e-12
        # Exact Pauli diamond = 2*(1-f); standard Choi lower and triangle upper coincide.
        p_err=1-f
        diamond_from_choi=float(np.linalg.norm(np.linalg.eigvalsh(Jt-np.outer(phi(d),phi(d).conj())),ord=1))
        max_pauli_error=max(max_pauli_error,abs(diamond_from_choi-2*p_err))
        assert abs(diamond_from_choi-2*p_err)<2e-12
        checks+=6

# Explicit coherent-rotation counterexample at fixed f.
for f in [.5,.9,.99,.999,.9999,.999999]:
    theta=2*math.asin(math.sqrt(1-f))
    U=np.diag([np.exp(-.5j*theta),np.exp(.5j*theta)])
    J=choi([U]); Jt=choi(frame_twirl([U],paulis1))
    observed=float(np.real(np.vdot(phi(2),J@phi(2))))
    assert abs(observed-f)<1e-12
    diamond_coherent=2*math.sin(theta/2)
    diamond_twirl=2*(1-f)
    assert abs(diamond_coherent-2*math.sqrt(1-f))<1e-12
    assert abs(float(np.linalg.norm(np.linalg.eigvalsh(Jt-np.outer(phi(2),phi(2).conj())),1))-diamond_twirl)<1e-12
    checks+=3

# Hidden frame-dependent noise, E_P = conj(P U P), bypasses the averaging benefit exactly.
f=.9999;theta=2*math.asin(math.sqrt(1-f))
U=np.diag([np.exp(-.5j*theta),np.exp(.5j*theta)])
ks_bypass=[]
for P in paulis1:
    EP=P@U@P.conj().T
    ks_bypass.append(P.conj().T@EP@P/2)
assert np.max(np.abs(choi(ks_bypass)-choi([U])))<2e-15
checks+=1

# Reliability allocation through each of N-1 idealized swapping gadgets.
s=.99; beta=.001; G=284; alpha=.05; lens=[200,1000,10000,1000000]
rows=[]
for L in lens:
    N=math.ceil(L/25)
    m=G*(N-1)
    dg=s*beta/m # per-operation diamond budget, not an achieved measured quantity
    qmax_pauli=dg/2
    qmax_general=(dg/(2*4))**2 # d=4, completely arbitrary gate noise
    shots_pauli=math.ceil(math.log(alpha)/math.log1p(-qmax_pauli))
    shots_general=math.log(alpha)/math.log1p(-qmax_general) if qmax_general>=1e-16 else -math.log(alpha)/qmax_general
    assert m*2*qmax_pauli<=s*beta*(1+1e-12)
    assert m*2*4*math.sqrt(qmax_general)<=s*beta*(1+1e-12)
    assert qmax_general<qmax_pauli
    rows.append(dict(distance_km=L,segments=N,swap_operations=m,postselection_s=s,additional_infidelity_beta=beta,
                     dmax_gate=dg,one_minus_choi_Pauli_limit=qmax_pauli,
                     one_minus_choi_general_limit=qmax_general,all_pass_shots_Pauli_95pct=shots_pauli,
                     all_pass_shots_general_95pct=shots_general,
                     resource_model='hypothetical G=284 gate positions for each swap; NOT verified R06 swap implementation'))
    checks+=4

with (DATA/'r13_diamond_choi_targets.csv').open('w',newline='') as fcsv:
    w=csv.DictWriter(fcsv,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
res=dict(verification_checks=checks,seed=13102026,
         max_pauli_twirl_offdiag=max_offdiag,max_Choi_fidelity_change=max_fdiff,
         max_Pauli_diamond_identity_error=max_pauli_error,
         coherent_example=dict(f=.9999,diamond_original=.02,diamond_twirl=.0002,improvement=100),
         adaptive_frame_attack_diamond=.02,
         scenario=rows, 
         interpretation='Mathematical requirements and Monte Carlo algebra tests; NOT a hardware result.')
(DATA/'r13_results.json').write_text(json.dumps(res,indent=2,ensure_ascii=False))

xs=np.logspace(-8,-1,220)
fig,ax=plt.subplots(figsize=(8.3,5.2))
ax.loglog(xs,np.minimum(2,2*np.sqrt(xs)),label=r'Coherent Z unitary: $2\sqrt{1-f}$',lw=2)
ax.loglog(xs,2*xs,label=r'Ideal Pauli-frame twirl: $2(1-f)$',lw=2)
ax.loglog(xs,np.minimum(2,8*np.sqrt(xs)),label=r'General $d=4$ Choi certificate: $8\sqrt{1-f}$',lw=1.7,ls='--')
ax.scatter([1e-4,1e-4],[.02,.0002],s=35,zorder=5)
ax.set(xlabel=r'Choi entanglement infidelity $1-f$',ylabel=r'Diamond distance $\|\mathcal{E}-\mathcal{I}\|_\diamond$',
       title='R13: Exact Pauli twirling versus coherent errors')
ax.grid(True,which='both',alpha=.23);ax.legend(loc='upper left',fontsize=9)
fig.tight_layout();fig.savefig(FIGS/'r13_frame_twirling.pdf');fig.savefig(FIGS/'r13_frame_twirling.png',dpi=175);plt.close(fig)

fig,ax=plt.subplots(figsize=(8.3,5.2))
L=[r['distance_km'] for r in rows]
ax.loglog(L,[r['one_minus_choi_Pauli_limit'] for r in rows],marker='o',label='Ideal frame-twirled Pauli channel')
ax.loglog(L,[r['one_minus_choi_general_limit'] for r in rows],marker='s',label='Arbitrary CPTP Choi certificate')
ax.set(xlabel='Network distance (km), 25 km nominal span',ylabel='Required gate Choi infidelity upper bound',
       title='R13: Illustrative unencoded per-gate diamond budgets')
ax.grid(True,which='both',alpha=.23);ax.legend(loc='upper right',fontsize=9)
fig.tight_layout();fig.savefig(FIGS/'r13_gate_requirements.pdf');fig.savefig(FIGS/'r13_gate_requirements.png',dpi=175);plt.close(fig)

print(json.dumps({k:v for k,v in res.items() if k!='scenario'},indent=2))
for x in rows:print(x['distance_km'],x['swap_operations'],f"Pauli_error<={x['one_minus_choi_Pauli_limit']:.6g}",f"general_error<={x['one_minus_choi_general_limit']:.6g}")
