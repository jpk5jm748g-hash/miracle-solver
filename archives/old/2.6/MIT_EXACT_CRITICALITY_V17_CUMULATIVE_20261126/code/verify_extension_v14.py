#!/usr/bin/env python3
"""V14 exact-interface verifier for weighted-phase and locally dressed circuits.

Finite numerical calculations corroborate, but do not replace, analytic proofs.
All checks use explicit statevectors, singular values, and independent transfer matrices.
"""
import itertools, json, math
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT/'data'
OUT.mkdir(parents=True, exist_ok=True)
I = np.eye(2, dtype=complex)
X = np.array([[0,1],[1,0]], complex)
Y = np.array([[0,-1j],[1j,0]], complex)
Z = np.diag([1,-1]).astype(complex)
P = [I,X,Y,Z]


def ry(a): return math.cos(a/2)*I - 1j*math.sin(a/2)*Y

def rz(a): return math.cos(a/2)*I - 1j*math.sin(a/2)*Z

def kron_all(seq):
    v = np.array([[1]], complex)
    for a in seq: v = np.kron(v,a)
    return v


def cp(phi): return np.diag([1,1,1,np.exp(1j*phi)]).astype(complex)

def concurrence(mat):
    return float(2*abs(np.linalg.det(mat))/np.linalg.norm(mat,'fro')**2)

def filter_success(mat):
    c=concurrence(mat)
    return float(1-math.sqrt(max(0.,1-c*c)))

def active_transfer(phases, out):
    M = np.array([[1,1],[1,np.exp(1j*phases[0])]], complex)
    for j in range(1,len(phases)):
        M = M @ np.diag([1,(-1)**out[j-1]]) @ np.array([[1,1],[1,np.exp(1j*phases[j])]], complex)
    return M

def direct_path_projection(phases, outcome):
    """Direct sum over computational bits, no transfer-matrix algorithm reuse."""
    ell=len(phases)
    n=ell+1
    M=np.zeros((2,2), complex)
    for bits in itertools.product((0,1),repeat=n):
        phase = sum(phases[j]*bits[j]*bits[j+1] for j in range(ell))
        sign = (-1)**sum(outcome[j-1]*bits[j] for j in range(1,n-1))
        M[bits[0],bits[-1]] += np.exp(1j*phase)*sign*(2.0**(-(2*n-2)/2))
    return M

def is_nonclifford(U):
    # A Clifford maps every Pauli to a Pauli, up to a scalar phase.
    twop=[np.kron(a,b) for a in P for b in P]
    residuals=[]
    for Q in twop[1:]:
        T=U@Q@U.conj().T
        best=min(np.linalg.norm(T - np.vdot(R,T)/4.0*R,'fro') for R in twop)
        residuals.append(float(best))
    return max(residuals)>1e-7, max(residuals)

phi=math.pi/2
assert is_nonclifford(cp(phi))[0], 'controlled-S must be non-Clifford'
CZ=cp(math.pi)
Urot=np.kron(ry(math.pi/8),I)@CZ@np.kron(ry(-math.pi/8),I)
assert is_nonclifford(Urot)[0], 'locally conjugated CZ is genuinely non-Clifford for this angle'

# Verify all X records on non-Clifford paths, including direct statevector oracle.
table=[]
max_transfer_err=0.0
for ell in range(1,7):
    phases=[phi]*ell
    a=(math.sqrt(2)-1)**ell
    c_bound=2*a/(1+a*a)
    p_bound=2*a*a/(1+a*a)
    probs=[]; concs=[]; filters=[]
    for out in itertools.product((0,1),repeat=ell-1):
        M=active_transfer(phases,out)
        D=direct_path_projection(phases,out)
        err=np.linalg.norm(M/np.linalg.norm(M,'fro')-D/np.linalg.norm(D,'fro'))
        max_transfer_err=max(max_transfer_err,err)
        assert err < 2e-12, (ell,out,err)
        c=concurrence(D)
        ps=filter_success(D)
        assert c >= c_bound-2e-12 and ps >= p_bound-2e-12, (ell,out,c,ps,c_bound,p_bound)
        assert c>0 and np.linalg.det(D)!=0
        probs.append(np.linalg.norm(D,'fro')**2)
        concs.append(c); filters.append(ps)
    assert abs(sum(probs)-1)<1e-12, (ell,sum(probs))
    table.append({'edges':ell,'outcomes':2**(ell-1),'min_concurrence':min(concs),
                  'certified_concurrence_lower_bound':c_bound,'min_filter_success':min(filters),
                  'certified_filter_lower_bound':p_bound, 'total_born_probability':sum(probs)})

# Clifford endpoint phi=pi yields deterministic Bell localization for arbitrary path length.
for ell in range(1,7):
    for out in itertools.product((0,1),repeat=ell-1):
        c=concurrence(active_transfer([math.pi]*ell,out))
        assert abs(c-1)<2e-12, (ell,out,c)

# Random heterogeneous active angles including non-Clifford and a nearly identity edge.
angles=[.18,math.pi/2,1.37,math.pi,.53]
prod_ratio=math.prod(abs(math.sin(x/2))/(1+abs(math.cos(x/2))) for x in angles)
minC=2*prod_ratio/(1+prod_ratio**2)
for out in itertools.product((0,1),repeat=len(angles)-1):
    M=active_transfer(angles,out)
    assert concurrence(M)>=minC-3e-12

# Three-qubit exact monitored instrument under a generic product of non-Clifford rotations.
plus=np.array([1,1], complex)/math.sqrt(2)
state=kron_all([plus,plus,plus]).reshape(-1)
for edge in [(0,1),(1,2)]:
    for mask in range(8):
        if ((mask >> (2-edge[0])) & 1) and ((mask >> (2-edge[1])) & 1):
            state[mask] *= -1
Ws=[ry(.371)@rz(.137), ry(.211)@rz(-.317), ry(-.401)@rz(.223)]
allW=kron_all(Ws)
dressed=allW@state
endW=np.kron(Ws[0],Ws[2])
Xbasis=[plus,np.array([1,-1], complex)/math.sqrt(2)]
max_branch_err=0.0
for basis in [list(np.eye(2,dtype=complex).T),Xbasis]:
    for xket in basis:
        bare=np.einsum('abc,b->ac',state.reshape(2,2,2),np.conjugate(xket)).reshape(-1)
        dressedket=Ws[1]@xket
        obs=np.einsum('abc,b->ac',dressed.reshape(2,2,2),np.conjugate(dressedket)).reshape(-1)
        err=np.linalg.norm(obs-endW@bare)
        max_branch_err=max(max_branch_err,err)
        assert err<1e-13
        assert abs(np.linalg.norm(obs)**2-0.5)<1e-13
        if basis is Xbasis: assert abs(concurrence(obs.reshape(2,2))-1)<1e-13
        else: assert concurrence(obs.reshape(2,2))<1e-13

# Trace distance / coherent-perturbation interface, and exact concurrence formula.
epslist=[.005,.05,.15,math.pi/8]
perturb=[]
ideal=CZ@np.kron(plus,plus)
for eps in epslist:
    W=np.diag([np.exp(-1j*eps),np.exp(1j*eps),np.exp(1j*eps),np.exp(-1j*eps)])
    psi=W@ideal
    C=concurrence(psi.reshape(2,2))
    expected=abs(math.cos(2*eps))
    assert abs(C-expected)<3e-14
    fidelity=abs(np.vdot(ideal,psi))**2
    assert abs(fidelity-math.cos(eps)**2)<3e-14
    half_trace=math.sqrt(max(0,1-fidelity))
    action=np.linalg.norm(W-np.eye(4),2)
    assert half_trace <= action+1e-13
    perturb.append({'epsilon':eps,'concurrence':C,'bell_fidelity':fidelity,
                    'trace_distance_from_ideal':half_trace,'unitary_norm_difference':action})

# Random measured-neighbor Z phases: direct amplitudes versus transfer matrices.
weighted_phases=[.18,math.pi/2,1.37,math.pi,.53]
local_phases=[.21,-.47,.13,.69]  # phases induced at four internal path sites
for outcomes in itertools.product((0,1),repeat=4):
    M=np.array([[1,1],[1,np.exp(1j*weighted_phases[0])]],complex)
    for j in range(1,5):
        M = M @ np.diag([1,(-1)**outcomes[j-1]*np.exp(1j*local_phases[j-1])])
        M = M @ np.array([[1,1],[1,np.exp(1j*weighted_phases[j])]],complex)
    D=np.zeros((2,2),complex)
    for bits in itertools.product((0,1),repeat=6):
        angle=sum(weighted_phases[j]*bits[j]*bits[j+1] for j in range(5))
        angle+=sum(local_phases[j-1]*bits[j] for j in range(1,5))
        sign=(-1)**sum(outcomes[j-1]*bits[j] for j in range(1,5))
        D[bits[0],bits[-1]] += np.exp(1j*angle)*sign*(2.0**(-5))
    assert np.linalg.norm(M/np.linalg.norm(M,'fro')-D/np.linalg.norm(D,'fro')) < 2e-12
    assert concurrence(D) >= minC-2e-12

# Two entangling layers, three changing local frames, and a complete 3-outcome
# quantum monitoring instrument: verify full pathwise telescoping and CPTP.
W0=np.eye(8,dtype=complex)
W1=kron_all([ry(.17),rz(.23),ry(-.19)])
W2=kron_all([rz(.12)@ry(.25),ry(.31),rz(-.41)])
W3=kron_all([ry(-.37),rz(-.27)@ry(.15),rz(.49)])
def cz_on_edge(a,b):
    u=np.eye(8,dtype=complex)
    for index in range(8):
        if (index>>(2-a))&1 and (index>>(2-b))&1:u[index,index]=-1
    return u
G1=cz_on_edge(0,1)
G2=cz_on_edge(1,2)
q_monitor=.63
K0=math.sqrt(q_monitor)*np.eye(8,dtype=complex)
Kz0=math.sqrt(1-q_monitor)*kron_all([I,np.diag([1,0]),I])
Kz1=math.sqrt(1-q_monitor)*kron_all([I,np.diag([0,1]),I])
assert np.linalg.norm(sum(K.conj().T@K for K in (K0,Kz0,Kz1))-np.eye(8))<1e-14
frame_telescoping_max_err=0.
for K in (K0,Kz0,Kz1):
    prod=(W3@K@W2.conj().T)@(W2@G2@W1.conj().T)@(W1@G1@W0.conj().T)
    wanted=W3@K@G2@G1
    frame_telescoping_max_err=max(frame_telescoping_max_err,np.linalg.norm(prod-wanted,'fro'))
    assert np.linalg.norm(prod-wanted,'fro')<1e-13
assert np.linalg.norm(sum((W3@K@W2.conj().T).conj().T@(W3@K@W2.conj().T)
                          for K in (K0,Kz0,Kz1))-np.eye(8)) < 1e-13

# Pinned-terminal 3x3 rhombus: exact 128-mask path-distance certificate.
from collections import Counter, deque
from fractions import Fraction
vertices=[(i,j) for i in range(3) for j in range(3)]
terminals=((0,0),(2,2))
interior=[v for v in vertices if v not in terminals]
neighbor_steps={(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)}
adj={v:[u for u in vertices if (u[0]-v[0],u[1]-v[1]) in neighbor_steps] for v in vertices}
def bfs_distance(survivors):
    todo=deque([(terminals[0],0)]);visited={terminals[0]}
    while todo:
        v,d=todo.popleft()
        if v==terminals[1]:return d
        for u in adj[v]:
            if u in survivors and u not in visited: visited.add(u);todo.append((u,d+1))
    return None
def dfs_exists(survivors):
    visited=set(); stack=[terminals[0]]
    while stack:
        v=stack.pop()
        if v==terminals[1]:return True
        if v in visited:continue
        visited.add(v)
        stack.extend(u for u in adj[v] if u in survivors and u not in visited)
    return False
hist=Counter()
for mask in range(1<<len(interior)):
    survivors=set(terminals)|{interior[j] for j in range(len(interior)) if mask&(1<<j)}
    dist=bfs_distance(survivors)
    assert (dist is not None)==dfs_exists(survivors)
    hist[-1 if dist is None else dist]+=1
assert hist == Counter({-1:77,4:51}) and sum(hist.values())==128
import sympy as sym
r=sym.sqrt(2)-1
exact_filter_lb=sym.simplify(sym.Rational(51,128)*2*r**8/(1+r**8))
assert sym.simplify(exact_filter_lb-(sym.Rational(51,128)-9*sym.sqrt(2)/32))==0
assert exact_filter_lb>0

# A local (nearest-neighbor, parallel-SWAP) construction of a volume-law endpoint.
# Begin with M adjacent EPR pairs and odd-even sort the endpoints into M left and M right qubits.
volume_law=[]
bell=np.array([1,0,0,1],complex)/math.sqrt(2)
for M in range(1,6):
    n=2*M
    psi=kron_all([bell]*M).reshape([2]*n)
    targets=[j//2 if j%2==0 else M+j//2 for j in range(n)]
    used_layers=0
    for layer in range(n):
        parity=layer%2
        swaps=[]
        for k in range(parity,n-1,2):
            if targets[k] > targets[k+1]:
                psi=np.swapaxes(psi,k,k+1)
                targets[k],targets[k+1]=targets[k+1],targets[k]
                swaps.append(k)
        used_layers+=bool(swaps)
    assert targets == list(range(n)), (M,targets)
    mat=psi.reshape(2**M,2**M)
    svals=np.linalg.svd(mat,compute_uv=False)
    evals=svals**2
    ent=float(-sum(v*math.log(v) for v in evals if v>1e-14))
    assert abs(ent - M*math.log(2)) < 1e-12, (M,ent)
    assert len(evals) == 2**M and all(abs(v-2**(-M))<1e-12 for v in evals)
    volume_law.append({'half_chain_qubits':M,'entropy_nats':ent,'unitary_swap_layers':used_layers,
                       'schmidt_rank':int(len(evals))})

out={'result':'PASS','nonclifford_controlled_phase_phi':phi,
     'nonclifford_locally_conjugated_CZ_angle':math.pi/8,
     'path_quantum_transfer_max_normalized_error':max_transfer_err,
     'rotated_instrument_max_branch_error':max_branch_err,
     'multitime_frame_telescoping_max_error':frame_telescoping_max_err,
     'weighted_path_certificate':table,'coherent_entangling_perturbations':perturb,
     'heterogeneous_path_min_concurrence_lower_bound':minC,
     'pinned_3x3_exact_connectivity_masks':{str(k):v for k,v in hist.items()},
     'pinned_3x3_weighted_Bell_yield_lower_bound_exact':str(exact_filter_lb),
     'pinned_3x3_weighted_Bell_yield_lower_bound_decimal':float(exact_filter_lb),
     'local_swap_volume_law_endpoint':volume_law,
     'physical_scope':'finite nonzero entanglement and heralded filtering; no generic stationary area-volume transition'}
(OUT/'v14_exact_nonclifford_checks.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
print('V14 PASS: weighted non-Clifford paths, Born normalization, all branches, gauge equivalence, coherent perturbation')
print('Maximum transfer error',max_transfer_err)
print('Gauge branch error',max_branch_err)
print('Multitime instrument telescoping error',frame_telescoping_max_err)
print('9-qubit exact controlled-S Bell-yield lower bound:',exact_filter_lb,'=',float(exact_filter_lb))
print('Minimum path concurrence and lower bound by path length:')
for line in table: print(line['edges'],line['min_concurrence'],line['certified_concurrence_lower_bound'])
