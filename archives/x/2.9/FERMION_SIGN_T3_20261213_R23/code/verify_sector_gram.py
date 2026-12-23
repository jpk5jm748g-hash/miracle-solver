#!/usr/bin/env python3
"""Independent CAR/Fock vs discrete HS Gram audit for repulsive Hubbard sectors.
Only NumPy/SciPy standard numerical linear algebra. No imported old project modules.
"""
import itertools, json, math, os
from pathlib import Path
import numpy as np
from scipy.linalg import expm

ROOT=Path(__file__).resolve().parent
if ROOT.name == "code": ROOT = ROOT.parent / "results"
N=4; BETA=0.71; M=int(os.environ.get("GRAM_M", "2")); T=0.63; THETA=0.37
U=np.array([0.52,0.81,0.63,0.76])

K=np.zeros((N,N),complex)
for x in range(N):
    y=(x+1)%N
    seam=-1 if x==N-1 else 1  # nontrivial Z2 holonomy
    hop=-T*seam*np.exp(1j*THETA/N)
    K[x,y]+=hop
    K[y,x]+=np.conj(hop)
D=np.diag([(-1)**x for x in range(N)])
assert np.linalg.norm(D@K@D+K)<1e-12
assert np.linalg.norm(K-K.conj().T)<1e-12

DIM=4**N
KIN=np.zeros((DIM,DIM),complex)
V=np.zeros(DIM)
sector={}

def occ(st,orb): return (st>>orb)&1

def car_hop(st,i,j):
    if not occ(st,j) or occ(st,i): return None
    sign=(-1)**((st&((1<<j)-1)).bit_count())
    tmp=st^(1<<j)
    sign*=(-1)**((tmp&((1<<i)-1)).bit_count())
    return tmp^(1<<i), sign

for st in range(DIM):
    p=sum(occ(st,x) for x in range(N))
    nd=sum(occ(st,x+N) for x in range(N))
    q=N-nd
    sector.setdefault((p,q),[]).append(st)
    V[st]=sum(U[x]*(occ(st,x)-.5)*(occ(st,x+N)-.5) for x in range(N))
    for spin in (0,1):
        for i in range(N):
            for j in range(N):
                if K[i,j]==0: continue
                trans=car_hop(st,i+N*spin,j+N*spin)
                if trans:
                    nxt,sgn=trans
                    KIN[nxt,st]+=sgn*K[i,j]
assert np.linalg.norm(KIN-KIN.conj().T)<1e-12

Zexact=np.zeros((N+1,N+1),dtype=float)
Zsplit=np.zeros_like(Zexact)
tau=BETA/M
for (p,q),states in sector.items():
    inds=np.array(states)
    H=KIN[np.ix_(inds,inds)]+np.diag(V[inds])
    Zexact[p,q]=np.exp(-BETA*np.linalg.eigvalsh(H)).sum()
    A=expm(-tau*KIN[np.ix_(inds,inds)])
    Q=A*np.exp(-tau*V[inds])[None,:]
    z=np.trace(np.linalg.matrix_power(Q,M))
    assert abs(z.imag)<1e-8
    Zsplit[p,q]=z.real

# An independently implemented HS transform of the repulsive sectors
# via the exact canonical attractive scalar-density channel.
E=expm(-tau*K)
lamb=np.arccosh(np.exp(tau*U/2))
pref=2.**(-N*M)*np.exp(-BETA*U.sum()/4)
Gram=np.zeros((N+1,N+1),complex)
mu=.37
mu_vals=[-.65,-.4,-.2,0.,.2,.4,.65]
Zgap={}
chi_integral=0.
min_positive=math.inf
max_complex_weight=0.
negative_weight_count=0
for vals in itertools.product((-1,1),repeat=N*M):
    s=np.array(vals).reshape(M,N)
    B=np.eye(N,dtype=complex)
    for layer in range(M):
        d=np.exp(lamb*s[layer]); B=E@(d[:,None]*B)
    coeffs=np.empty(N+1,complex)
    coeffs[0]=1
    coeffs[N]=np.linalg.det(B)
    for p in range(1,N):
        coeffs[p]=sum(np.linalg.det(B[np.ix_(ss,ss)]) for ss in itertools.combinations(range(N),p))
    weight=pref*np.exp(-np.sum(s*lamb))
    Gram+=weight*np.outer(coeffs,np.conj(coeffs))
    cross=coeffs[1]*np.conj(coeffs[2])
    max_complex_weight=max(max_complex_weight,float(abs(cross.imag)))
    negative_weight_count += int(cross.real < -1e-12)
    f=coeffs.sum(); fprime=np.arange(N+1)@coeffs
    chi_integral+=weight*abs(fprime-N/2*f)**2
    min_positive=min(min_positive,weight)

relative=float(np.max(np.abs(Gram-Zsplit)/np.maximum(1.,np.abs(Zsplit))))
assert relative<2e-12, relative
assert np.max(np.abs(Gram.imag))<2e-11
geig=np.linalg.eigvalsh(0.5*(Gram+Gram.conj().T))
assert geig[0]>0, geig
assert np.max(np.abs(Zexact-Zexact.T))<1e-10  # spin-reflection + P-H symmetry

# charge Q=N_up+N_down-N=p-q; spin S=N_up-N_down=p+q-N
pp,qq=np.meshgrid(np.arange(N+1),np.arange(N+1),indexing='ij')
Z0=Zexact.sum()
Q=pp-qq; S=pp+qq-N
zcharge=lambda v: np.sum(Zexact*np.exp(BETA*v*Q))
zspin=lambda v: np.sum(Zexact*np.exp(BETA*v*S))
spincharge_exact=[]; spincharge_hs=[]
for v in mu_vals:
    x=np.exp(BETA*v)
    powers=x**np.arange(N+1)
    A=np.exp(-BETA*v*N/2)*powers
    BB=np.exp(BETA*v*N/2)/powers
    zh_s=(A@Gram@np.conj(A)).real
    zh_c=(A@Gram@np.conj(BB)).real
    zs,zq=zspin(v),zcharge(v)
    spincharge_exact.append([v,float(zs),float(zq),float(zs-zq)])
    spincharge_hs.append([v,float(zh_s),float(zh_c),float(zh_s-zh_c)])
    assert zs>=zq-1e-9
    assert abs(zh_s-zs)<max(1e-8,.005*zs)  # finite-M vs exact Gibbs (Trotter)

# Fock and HS curvature checks at beta=.71 using precise, independently computed Gibbs traces
P=Zexact/Z0
varS=np.sum(P*S*S)-(np.sum(P*S))**2
varQ=np.sum(P*Q*Q)-(np.sum(P*Q))**2
chi_diff=(BETA/N)*(varS-varQ)
P_M=Zsplit/Zsplit.sum()
varSM=np.sum(P_M*S*S)-(np.sum(P_M*S))**2
varQM=np.sum(P_M*Q*Q)-(np.sum(P_M*Q))**2
chi_split=(BETA/N)*(varSM-varQM)
chi_from_integral=4*BETA*chi_integral/(N*Zsplit.sum())
assert abs(chi_split-chi_from_integral)<1e-11
assert chi_diff>0

# Gauge transformation of full K: exact canonical Gram is unchanged
phase=np.exp(1j*np.array([.11,-.26,.34,-.19])); g=np.diag(phase)
K2=g@K@g.conj().T
assert np.linalg.norm(K2-K2.conj().T)<1e-12
E2=expm(-tau*K2)
probe=np.arange(N*M).reshape(M,N)%2*2-1
B1=np.eye(N,dtype=complex); B2=np.eye(N,dtype=complex)
for layer in range(M):
    dl=np.exp(lamb*probe[layer])
    B1=E@(dl[:,None]*B1)
    B2=E2@(dl[:,None]*B2)
assert np.linalg.norm(B2-g@B1@g.conj().T)<1e-12

out={
    'date_kst':'2026-11-20', 'N':N,'M':M,'beta':BETA,'U':U.tolist(),'hopping':T,'flux_theta':THETA,'Z2_seam':-1,
    'bipartite_residual':float(np.linalg.norm(D@K@D+K)),
    'HS_vs_independent_CAR_Trotter_relative_max':relative,
    'Gram_eigenvalues':geig.tolist(),
    'max_imaginary_offdiagonal_HS_integrand_1_2':max_complex_weight,
    'negative_real_offdiagonal_HS_integrand_count_1_2':negative_weight_count, 'Gram_min_eigenvalue':float(geig[0]),
    'Cauchy_Schwarz_max_margin':float(max(Zsplit[p,q]**2-Zsplit[p,p]*Zsplit[q,q] for p in range(N+1) for q in range(N+1))),
    'spin_charge_unsliced':spincharge_exact,
    'spin_charge_trotter_HS':spincharge_hs,
    'chi_spin_minus_chi_charge_unsliced':float(chi_diff),
    'chi_spin_minus_chi_charge_trotter':float(chi_split),
    'chi_spin_minus_chi_charge_positive_integral':float(chi_from_integral),
    'finite_M_vs_original_0field_rel':float((Zsplit.sum()-Z0)/Z0),
    'gauge_covariance_residual':float(np.linalg.norm(B2-g@B1@g.conj().T))
}
ROOT.joinpath('gram_verification'+('' if M==2 else '_M'+str(M))+'.json').write_text(json.dumps(out,indent=2))
for key,value in out.items():
    if key not in ('spin_charge_unsliced','spin_charge_trotter_HS'): print(key,value)
print('PASS independent CAR / auxiliary-field Gram / susceptibility / gauge')
