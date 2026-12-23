#!/usr/bin/env python3
"""R7 exact finite-matrix algebra checks; unital non-Hermitian jumps and Pauli rigidity.
All checks are cross-checks, not interval arithmetic proof.
"""
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[1]
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],dtype=complex)
Y=np.array([[0,-1j],[1j,0]],dtype=complex)
Z=np.diag([1,-1]).astype(complex)
SPLUS=(X+1j*Y)/2
SMINUS=(X-1j*Y)/2
L=3
N=2*L
DIM=2**N
ID=np.eye(DIM,dtype=complex)

def op(q,site):
    m=np.array([[1]],dtype=complex)
    for i in range(N):m=np.kron(m,q if i==site else I)
    return m

def c(a,b):return a@b-b@a

def hs2(x):return float(np.linalg.norm(x,'fro')**2/DIM)

def tau(x):return np.trace(x)/DIM

def adj(H,K,jumps):
    out=1j*c(K,H)
    for rate,F in jumps:
        FF=F.conj().T@F
        out+=rate*(F.conj().T@H@F-(FF@H+H@FF)/2)
    return out

def unital_defect(jumps):
    return sum((rate*c(F,F.conj().T) for rate,F in jumps),np.zeros((DIM,DIM),complex))

lx=[op(X,r) for r in range(L)]
lz=[op(Z,r) for r in range(L)]
gp=[op(SPLUS,L+r) for r in range(L)]
gm=[op(SMINUS,L+r) for r in range(L)]
J,g,h=0.67,0.41,0.23
gamma=0.19
H=sum((J*lz[r]@lz[(r+1)%L]+g*lx[r]+h*lz[r] for r in range(L)),np.zeros((DIM,DIM),complex))
# An independently arbitrary coherent gauge term does not affect logical energy.
K=H+0.2*op(Z,L)+0.16*op(X,L+1)
prot=[]
leak=[]
for r in range(L):
    prot.extend([(gamma,gp[r]),(gamma,gm[r])])
    leak.extend([(gamma,lz[r]@gp[r]),(gamma,lz[r]@gm[r])])

# Unital non-Hermitian jump protection.
y0=adj(H,K,prot)
y1=adj(H,K,leak)
assert np.linalg.norm(unital_defect(prot))<1e-12
assert np.linalg.norm(unital_defect(leak))<1e-12
assert np.linalg.norm(y0)<1e-12
expected=-2*gamma*g*sum(lx)
assert np.linalg.norm(y1-expected)<1e-12

def dirichlet(y,jumps,O):
    lhs=float(np.real(tau(O@y)))
    rhs=-0.5*sum(rate*hs2(c(F,O)) for rate,F in jumps)
    return lhs,rhs

res0=dirichlet(y0,prot,H)
res1=dirichlet(y1,leak,H)
assert abs(res0[0]-res0[1])<1e-11
assert abs(res1[0]-res1[1])<1e-11
assert abs(res1[0]+2*gamma*g*g*L)<1e-11
rho=ID/DIM
for r in range(L):rho=rho@(ID+lx[r])
assert abs(np.trace(rho)-1)<1e-12
# product |+> state on logical spins and maximally mixed gauge state
initial_energy_slope=float(np.real(np.trace(rho@y1))/L)
assert abs(initial_energy_slope+2*gamma*g)<1e-11

# Direct 64-dimensional open-system time evolution, independently from the
# exact instantaneous generator and norm ledger; no stroboscopic approximation.
def evolve(jumps,tfinal):
    def rhs(t,y):
        R=y.reshape(DIM,DIM)
        out=-1j*c(K,R)
        for rate,F in jumps:
            FF=F.conj().T@F
            out+=rate*(F@R@F.conj().T-(FF@R+R@FF)/2)
        return out.ravel()
    sol=solve_ivp(rhs,(0,tfinal),rho.reshape(-1),method='DOP853',rtol=4e-11,atol=2e-12)
    assert sol.success
    R=sol.y[:,-1].reshape(DIM,DIM)
    assert abs(np.trace(R)-1)<1e-9
    return float(np.real(np.trace(H@(R-rho))/L)),sol.nfev

rho=ID/DIM
for r in range(L):rho=rho@(ID+lx[r])
tfinal=0.20
protected_energy_change,nf_prot=evolve(prot,tfinal)
leaky_energy_change,nf_leak=evolve(leak,tfinal)
assert abs(protected_energy_change)<1e-9
assert abs(leaky_energy_change)<(2*(2*abs(J)+abs(g)+abs(h))*2*gamma*tfinal)+1e-9

# Exact local Pauli twirl rigidity with a genuinely non-Hermitian 4x4 local matrix.
rng=np.random.default_rng(20261118)
F=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
P=[np.kron(v,I) for v in [I,X,Y,Z]]
project=sum(p@F@p for p in P)/4
assert np.linalg.norm(project-np.kron(I,np.trace(F.reshape(2,2,2,2),axis1=0,axis2=2)/2))<1e-12
loc_hs2=lambda a:float(np.linalg.norm(a,'fro')**2/4)
rigidity_lhs=loc_hs2(F-project)
rigidity_rhs=sum(loc_hs2(c(F,p)) for p in P[1:])/8
assert abs(rigidity_lhs-rigidity_rhs)<1e-12

# Local logical Pauli rigidity ledger: -tau(P(L*P - i[H,P]))=4*gamma*distance^2.
# Use a matched pair of distinct non-Hermitian jumps on a single local rung.
F_p=np.kron(Z,SPLUS)
F_m=np.kron(Z,SMINUS)
proj=lambda a:sum(p@a@p for p in P)/4
sum_dist=sum(gamma*loc_hs2(a-proj(a)) for a in [F_p,F_m])
Dlocal=lambda A:sum((gamma*(a.conj().T@A@a - (a.conj().T@a@A+A@a.conj().T@a)/2) for a in [F_p,F_m]),np.zeros((4,4),complex))
channel_ledger=-sum(float(np.real(np.trace(p@Dlocal(p))/4)) for p in P[1:])
assert abs(channel_ledger-4*sum_dist)<1e-12

# A three-level, nonunital exact energy-conservation example: two branching jumps
# from the middle energy to opposite ends cancel the energy drift for every state.
H3=np.diag([-1,0,1]).astype(complex)
Fa=np.zeros((3,3),complex);Fb=np.zeros((3,3),complex)
Fa[0,1]=1; Fb[2,1]=1
Y3=sum((F.conj().T@H3@F-0.5*(F.conj().T@F@H3+H3@F.conj().T@F) for F in [Fa,Fb]),np.zeros((3,3),complex))
unital3=sum((F@F.conj().T-F.conj().T@F for F in [Fa,Fb]),np.zeros((3,3),complex))
assert np.linalg.norm(Y3)<1e-12
assert np.linalg.norm(unital3)>0
assert np.linalg.norm(c(Fa,H3))>0

# A nonunital single amplitude jump is deliberately excluded from the iff proof.
nonunital=np.linalg.norm(unital_defect([(gamma,lz[0]@gp[0])]))
assert nonunital>0
results={
 'model':{'L':L,'dimension':DIM,'J':J,'g':g,'h':h,'gamma':gamma},
 'protected_nonhermitian_unital':{'unital_defect':float(np.linalg.norm(unital_defect(prot))),'energy_drift_operator_norm':float(np.linalg.norm(y0,2)),'dirichlet_lhs':res0[0],'dirichlet_rhs':res0[1]},
 'symmetry_breaking_nonhermitian_unital':{'unital_defect':float(np.linalg.norm(unital_defect(leak))),'energy_drift_identity_max_error':float(np.max(np.abs(y1-expected))),'normalized_trace_dirichlet_lhs':res1[0],'normalized_trace_dirichlet_rhs':res1[1],'expected_dirichlet':-2*gamma*g*g*L,'initial_energy_density_slope':initial_energy_slope,'exact_slope':-2*gamma*g},
 'pauli_rigidity':{'normalized_distance_squared':rigidity_lhs,'commutator_rhs':rigidity_rhs,'finite_channel_dirichlet_sum':channel_ledger,'finite_channel_distance_rhs':4*sum_dist},
 'finite_time':{'t':tfinal,'protected_energy_density_change':protected_energy_change,'symmetry_breaking_energy_density_change':leaky_energy_change,'general_local_upper_bound':4*gamma*(2*abs(J)+abs(g)+abs(h))*tfinal,'solver_calls':{'protected':nf_prot,'leaky':nf_leak}},
 'single_nonunital_jump_defect':float(nonunital),
 'nonunital_three_level_cancellation':{'energy_drift_norm':float(np.linalg.norm(Y3)),'unital_defect':float(np.linalg.norm(unital3)),'noncommuting_jump':float(np.linalg.norm(c(Fa,H3)))},
 'status':'PASS'
}
(ROOT/'results'/'verification_r7.json').write_text(json.dumps(results,indent=2)+'\n',encoding='utf8')
print(json.dumps(results,indent=2))
