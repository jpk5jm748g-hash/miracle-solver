#!/usr/bin/env python3
"""R05 independent finite-matrix verification and original model-generated figures.

Run from the cumulative archive root, or using this script's absolute path.
Checks exact permutation cones, full Hilbert SWAP, partial exchange channel,
seam graph metrics, independent Gaussian quadrature, Choi/CP, flagged erasure.
"""
import json, math
from collections import deque
from pathlib import Path
from itertools import product
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.linalg import expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
FIG=ROOT/'figures'; RES=ROOT/'results'
FIG.mkdir(exist_ok=True); RES.mkdir(exist_ok=True)
TOL=1.0e-10
checks=[]
max_direct_error=0.0

def assertion(name, error, tol=TOL, **extra):
    global max_direct_error
    error=float(abs(error))
    assert np.isfinite(error) and error < tol, f'{name} failed {error:.4g} (tol {tol})'
    checks.append(dict(name=name, absolute_error=error, tolerance=tol, **extra))
    max_direct_error=max(max_direct_error,error)

def maxerr(a,b):
    return np.max(np.abs(np.asarray(a)-np.asarray(b)))

def swap(n,u,v,base=2):
    D=base**n
    P=np.zeros((D,D),complex)
    for index in range(D):
        digits=[]; t=index
        for _ in range(n):
            digits.append(t%base);t//=base
        digits=digits[::-1]
        digits[u],digits[v]=digits[v],digits[u]
        target=0
        for z in digits:target=target*base+z
        P[target,index]=1
    return P

def exchange(n,u,v,J,base=2):
    D=base**n
    return 2*J*(swap(n,u,v,base)-np.eye(D))

def pauli(n,site,matrix):
    op=np.eye(1,dtype=complex)
    for k in range(n):
        op=np.kron(op,matrix if k==site else np.eye(2))
    return op

X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1,-1]); I2=np.eye(2)

# Full 2-site exchange: both couplings signs and exchange identity
for J in [0.37,1.0,1.8,-0.65,-1.25]:
    P=swap(2,0,1);H=exchange(2,0,1,J)
    Hspin=J*(np.kron(X,X)+np.kron(Y,Y)+np.kron(Z,Z)-np.eye(4))
    assertion(f'exchange_pauli_identity_J{J}',maxerr(H,Hspin))
    U=expm(-1j*math.pi/(4*abs(J))*H)
    assertion(f'full_qubit_SWAP_J{J}',maxerr(U,P))

# Demonstrate genuine noncommutation of adjacent layers
A=exchange(3,0,1,1);B=exchange(3,1,2,0.8)
assertion('noncommuting_bracket_lower_positive', max(0.0,1.0-np.linalg.norm(A@B-B@A)),tol=1.e-9)
# direct norm of commutator is strictly nonzero
assert np.linalg.norm(A@B-B@A)>1

# Exact full-many-body state transfer, causal zero, sharp Pauli 2
for d in [1,2,3,4]:
    n=d+1; dim=2**n
    U=np.eye(dim,dtype=complex)
    for j in range(d):
        P=swap(n,j,j+1)
        U=P@U
        if j<d-1:
            bout=U.conj().T@pauli(n,d,Z)@U
            com=bout@pauli(n,0,X)-pauli(n,0,X)@bout
            assertion(f'depth{d}_layer{j+1}_exact_no_signalling',np.linalg.norm(com,ord=2))
    expected=pauli(n,0,Z)
    transported=U.conj().T@pauli(n,d,Z)@U
    assertion(f'depth{d}_pauli_exact_transport',maxerr(transported,expected))
    com=transported@pauli(n,0,X)-pauli(n,0,X)@transported
    assertion(f'depth{d}_sharp_commutator_norm2',abs(np.linalg.norm(com,ord=2)-2))
    assertion(f'depth{d}_unitarity',maxerr(U.conj().T@U,np.eye(dim)))

# Finite-region stability of the local infinite-volume automorphism:
# same pair sequence, variable external spins, no boundary approximations.
for n in [5,6,7]:
    D=2**n
    U=np.eye(D,dtype=complex)
    for u,v in [(1,2),(2,3)]:
        U=swap(n,u,v)@U
    actual=U.conj().T@pauli(n,3,Z)@U
    assertion(f'infinite_volume_local_stability_finite_N{n}',maxerr(actual,pauli(n,1,Z)))

# Floquet alternating matching circuit on even ring
for N in [4,6,8]:
    m0=[(k,k+1) for k in range(0,N,2)]
    m1=[(k,k+1) for k in range(1,N-1,2)]+[(N-1,0)]
    # permutation only avoids 2^N matrix blowup
    position=list(range(N))
    for step in range(N):
        for a,b in (m0 if step%2==0 else m1):
            position[a],position[b]=position[b],position[a]
        assertion(f'Floquet_N{N}_step{step+1}',abs(position.index(0)-((step+1)%N)))

# BFS against analytical twisted and 3-torus distances

def bfs(start,neighbor):
    D={start:0};Q=deque([start])
    while Q:
        v=Q.popleft()
        for w in neighbor(v):
            if w not in D:D[w]=D[v]+1;Q.append(w)
    return D

def twisted_neighbors(N,node):
    i,a=node
    out=[]
    if i>0:out.append((i-1,a))
    else:out.append((N-1,1-a))
    if i<N-1:out.append((i+1,a))
    else:out.append((0,1-a))
    return out

def twistdist(N,u,v):
    i,a=u;j,b=v
    return min(abs(j-i+m*N) for m in range(-4,5) if (m-(a-b))%2==0)

for N in range(3,10):
    nodes=list(product(range(N),range(2)))
    for start in nodes:
        dist=bfs(start,lambda v:twisted_neighbors(N,v))
        for end in nodes:
            assertion(f'twist_N{N}_{start}_{end}',abs(dist[end]-twistdist(N,start,end)))

dims=(4,5,6)
def nn3(node):
    for j in range(3):
        for direction in [-1,1]:
            dst=list(node); dst[j]=(dst[j]+direction)%dims[j]
            yield tuple(dst)
for root in [(0,0,0),(1,2,3),(3,1,5)]:
    distances=bfs(root,nn3)
    for v in product(*(range(d) for d in dims)):
        dsum=sum(min((v[j]-root[j])%dims[j],(root[j]-v[j])%dims[j]) for j in range(3))
        assertion(f'T3_from{root}_to{v}',abs(distances[v]-dsum))

# Partial-exchange full 2^n Hilbert matrix vs exact AD channel.
def channel_output(n,angles,rho):
    dm=np.kron(rho,np.diag([1.0]+[0.0]*(2**(n-1)-1)))
    full=np.eye(2**n,dtype=complex)
    for edge,angle in enumerate(angles):
        full=expm(-1j*angle*exchange(n,edge,edge+1,1))@full
    out=full@dm@full.conj().T
    env=2**(n-1)
    return np.einsum('iaib->ab',out.reshape(env,2,env,2))

rho=np.array([[0.68,0.11+0.17j],[0.11-0.17j,0.32]],complex)
assert np.linalg.eigvalsh(rho).min()>0
for angles in [[0.1],[0.34,0.28],[0.78,0.49,0.3],[math.pi/4]*3,[math.pi/4,0.39,math.pi/4,0.27]]:
    n=len(angles)+1
    out=channel_output(n,angles,rho)
    amps=[-1j*np.exp(2j*a)*np.sin(2*a) for a in angles]
    amp=np.prod(amps)
    eta=abs(amp)**2
    target=np.array([[rho[0,0]+(1-eta)*rho[1,1],np.conj(amp)*rho[0,1]],
                     [amp*rho[1,0],eta*rho[1,1]]],complex)
    assertion(f'partial_AD_depth{len(angles)}_{angles[0]:.3f}',maxerr(out,target))

# Gaussian independent quadrature + exact full SU(4) dynamics
nodes,weights=hermgauss(64)
for V in [.002,.015,.07,.15]:
    qerr=nodes*math.sqrt(2*V)
    ww=weights/math.sqrt(math.pi)
    a=(1+math.exp(-8*V))/2
    mean_amp=0j;mean_prob=0.;out=np.zeros((2,2),complex)
    for error,w in zip(qerr,ww):
        amp=-1j*np.exp(2j*(math.pi/4+error))*math.sin(2*(math.pi/4+error))
        mean_amp+=w*amp;mean_prob+=w*abs(amp)**2
        out+=w*channel_output(2,[math.pi/4+error],rho)
    assertion(f'gauss_quadrature_coherence_V{V}',abs(mean_amp-a))
    assertion(f'gauss_quadrature_occupation_V{V}',abs(mean_prob-a))
    target=np.array([[rho[0,0]+(1-a)*rho[1,1],a*rho[0,1]],
                     [a*rho[1,0],a*rho[1,1]]],complex)
    assertion(f'gauss_full_matrix_V{V}',maxerr(out,target))

# Stinespring Kraus, Choi partial transpose, complementary eigenvalues
for Aparam in [.15,.4,.6,.9,.995]:
    k0=np.diag([1.,Aparam]);k1=np.diag([0.,math.sqrt(Aparam-Aparam**2)])
    k2=math.sqrt(1-Aparam)*np.array([[0,1],[0,0]])
    ks=[k0,k1,k2]
    completeness=sum(k.conj().T@k for k in ks)
    assertion(f'gauss_kraus_TP_A{Aparam}',maxerr(completeness,I2))
    direct=sum(k@rho@k.conj().T for k in ks)
    target=np.array([[rho[0,0]+(1-Aparam)*rho[1,1],Aparam*rho[0,1]],
                     [Aparam*rho[1,0],Aparam*rho[1,1]]],complex)
    assertion(f'gauss_kraus_channel_A{Aparam}',maxerr(direct,target))
    phi=np.zeros(4,complex);phi[0]=phi[3]=1/math.sqrt(2)
    bell=np.outer(phi,phi.conj())
    C=sum(np.kron(I2,k)@bell@np.kron(I2,k).conj().T for k in ks)
    PT=C.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
    assert np.linalg.eigvalsh(PT).min() < -1e-8
    assertion(f'gauss_choi_trace_A{Aparam}',abs(np.trace(C)-1))
    for p in [0.2,0.5,0.8]:
        r=np.diag([1-p,p]);G=np.array([[np.trace(ki@r@kj.conj().T) for kj in ks] for ki in ks],complex)
        eig=np.linalg.eigvalsh(G)
        discr=(1-(1-Aparam)*p)**2-4*p*(1-p)*Aparam*(1-Aparam)
        xi=np.array([(1-(1-Aparam)*p-math.sqrt(discr))/2,(1-Aparam)*p,
                     (1-(1-Aparam)*p+math.sqrt(discr))/2])
        assertion(f'gauss_env_eigs_A{Aparam}_p{p}',maxerr(np.sort(eig),np.sort(xi)))

# Flagged qutrit SWAP and erasure Lindblad
for J in [.45,-1.1]:
    P3=swap(2,0,1,base=3);H3=exchange(2,0,1,J,base=3)
    assertion(f'qutrit_SWAP_J{J}',maxerr(expm(-1j*math.pi/(4*abs(J))*H3),P3))
for rate,dwell in [(0.,.5),(.3,.4),(1.2,1.1),(.9,.09)]:
    Ls=[]
    for k in [0,1]:
        L=np.zeros((3,3),complex);L[2,k]=math.sqrt(rate); Ls.append(L)
    I3=np.eye(3)
    G=np.zeros((9,9),complex)
    for L in Ls:
        D=L.conj().T@L
        G+=np.kron(L.conj(),L)-.5*np.kron(I3,D)-.5*np.kron(D.T,I3)
    initial=np.zeros((3,3),complex);initial[:2,:2]=rho
    final=expm(dwell*G)@initial.reshape(9,order='F')
    final=final.reshape(3,3,order='F')
    q=math.exp(-rate*dwell)
    expected=np.zeros((3,3),complex);expected[:2,:2]=q*rho;expected[2,2]=1-q
    assertion(f'Lindblad_exact_erasure_rate{rate}_dwell{dwell}',maxerr(final,expected))

# Path reliability: exhaustive simple path cross check shortest nonnegative weights
edges={(0,1):.91,(1,3):.85,(0,2):.98,(2,3):.97,(1,2):.89}
adj={v:[] for v in range(4)}
for (u,v),q in edges.items():
    adj[u].append((v,q));adj[v].append((u,q))
paths=[]
def dfs(u,visited,cost,seq):
    if u==3:
        paths.append((cost,seq));return
    for v,q in adj[u]:
        if v not in visited:
            dfs(v,visited|{v},cost-math.log(q),seq+[v])
dfs(0,{0},0.,[0])
paths.sort()
# Independent Dijkstra implementation
import heapq
heap=[(0.,0,[0])];found=None;seen=set()
while heap:
    c,u,path=heapq.heappop(heap)
    if u in seen:continue
    seen.add(u)
    if u==3:found=(c,path);break
    for v,q in adj[u]:
        if v not in seen:heapq.heappush(heap,(c-math.log(q),v,path+[v]))
assertion('route_weighted_Dijkstra_exhaustive_cost',abs(found[0]-paths[0][0]))
assertion('route_weighted_Dijkstra_exhaustive_path',0.0 if found[1]==paths[0][1] else 1.)

# Four original scientific plots, deterministic no data fitting
plt.rcParams.update({'font.size':9,'axes.titlesize':11,'axes.labelsize':10,'figure.dpi':120})
def export(name):
    plt.tight_layout()
    plt.savefig(FIG/f'{name}.pdf',bbox_inches='tight',metadata={'Creator':'R05 deterministic verification'})
    plt.savefig(FIG/f'{name}.png',dpi=170,bbox_inches='tight')
    plt.close()

fig,ax=plt.subplots(figsize=(8.1,3.8))
for d in [2,4,6,8]:
    depths=np.arange(0,11)
    ax.step(depths,np.where(depths>=d,2.,0.),where='post',label=f'distance d={d}',lw=1.8)
ax.set(xlabel='Matching-layer depth D',ylabel='Attainable Pauli commutator norm',ylim=(-.15,2.35),
       title='Exact zero outside the circuit cone; full SWAP saturates at D=d')
ax.set_yticks([0,1,2]);ax.grid(alpha=.25);ax.legend(ncol=4,fontsize=8)
export('r05_sharp_depth')

N=7
Tdist=bfs((0,0),lambda x:twisted_neighbors(N,x))
fig,axes=plt.subplots(2,1,figsize=(8.1,3.6),sharex=True)
for a,ax in enumerate(axes):
    ds=[Tdist[(j,a)] for j in range(N)]
    ax.bar(np.arange(N),ds,alpha=.8)
    ax.set_ylabel(f'fiber {a}\ndistance')
    ax.set_ylim(0,N+1);ax.set_yticks(range(0,N+2,2));ax.grid(axis='y',alpha=.2)
    for j,d in enumerate(ds):ax.text(j,d+.13,str(d),ha='center',fontsize=8)
axes[0].set_title('Two-fiber Z2 seam exchange (N=7): shortest-hop depth from (0,0)')
axes[-1].set_xlabel('Longitudinal cell j');axes[-1].set_xticks(range(N))
export('r05_twisted_routes')

fig,ax=plt.subplots(figsize=(8.1,3.8))
d=np.arange(0,46)
for q in [.99,.97,.94,.90]:
    cap=np.maximum(0,2*q**d-1)
    ax.plot(d,cap,lw=2,label=f'hop survival q={q:.2f}')
ax.set(xlabel='Path length d (independent erasure dwells)',ylabel='Quantum capacity (qubits/use)',
       title='Exact zero-capacity thresholds for flagged local erasure')
ax.grid(alpha=.3);ax.legend();ax.set_ylim(-.03,1.03)
export('r05_erasure_capacity')

fig,ax=plt.subplots(figsize=(8.1,3.8))
d=np.arange(0,41)
for V in [.005,.02,.06]:
    a=(1+math.exp(-8*V))/2
    A=a**d
    ax.plot(d,A,lw=2,label=f'Gaussian exact pop.=coherence, V={V:g}')
    ax.plot(d,np.sqrt(A),ls='--',alpha=.6,label=f'pure-AD coherence (incorrect), V={V:g}')
ax.set(xlabel='Independent imperfect SWAP pulses d',ylabel='Normalized population or coherence factor',
       title='Gaussian pulse-phase error: exact coherence differs from amplitude damping')
ax.set_ylim(0,1.04);ax.grid(alpha=.2);ax.legend(ncol=2,fontsize=7)
export('r05_gaussian_exchange')

summary={
 'revision':'R05', 'timestamp_kst':'2026-11-16', 'status':'ALL_R05_FINITE_CHECKS_PASS',
 'assertion_count':len(checks), 'max_direct_matrix_or_formula_abs_error':max_direct_error,
 'noncommuting_bracket_frobenius_norm':float(np.linalg.norm(A@B-B@A)) if False else float(np.linalg.norm(exchange(3,0,1,1)@exchange(3,1,2,.8)-exchange(3,1,2,.8)@exchange(3,0,1,1))),
 'geometry_tested':{'twisted_longitudinal_sizes':list(range(3,10)), 'three_torus':list(dims)},
 'notes':[
   'Proofs are independent of double-precision tests.',
   'No heuristic universal continuous-time speed was asserted.',
   'Gaussian pulse errors are independent between edges; exchange and Lindblad dwell are sequential.'
 ], 'checks':checks}
(RES/'r05_routes_verification.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n')
(RES/'r05_routes_verification.txt').write_text(
 f"R05 PASS: {len(checks)} independent deterministic assertions; max direct abs discrepancy {max_direct_error:.3e}; "
 f"3D torus {dims}, Z2 seam lengths 3..9.\n")
print((RES/'r05_routes_verification.txt').read_text(),end='')
