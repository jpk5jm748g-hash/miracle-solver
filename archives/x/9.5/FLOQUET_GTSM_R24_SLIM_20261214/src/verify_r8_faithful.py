#!/usr/bin/env python3
"""Independent 6-physical-qubit audit for R8 nonunital faithful-state theorem.
Units hbar=1. Column-major Liouville vectorization. No hardware data.
"""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.sparse import csc_matrix, identity, kron as spkron
from scipy.sparse.linalg import expm_multiply

ROOT=Path(__file__).resolve().parents[1]
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1.,-1.]).astype(complex)
N=6; d=2**N; L=3

def embed(ops):
    out=np.array([[1.]],complex)
    for op in ops: out=np.kron(out,op)
    return out

def op(site,mat):
    a=[I]*N; a[site]=mat; return embed(a)

def hs(A): return np.linalg.norm(A,'fro')
def comm(A,B): return A@B-B@A

def dag(A):return A.conj().T
Zl=[op(2*r,Z) for r in range(L)]
Xl=[op(2*r,X)@op(2*r+1,X) for r in range(L)]
Zg=[op(2*r,Z)@op(2*r+1,Z) for r in range(L)]
Xg=[op(2*r+1,X) for r in range(L)]
Yg=[1j*Xg[r]@Zg[r] for r in range(L)]
Fdown=[(Xg[r]+1j*Yg[r])/2 for r in range(L)]
Fup=[(Xg[r]-1j*Yg[r])/2 for r in range(L)]
J=0.67; g=0.41; h=0.23
H=sum((J*Zl[r]@Zl[(r+1)%L]+g*Xl[r]+h*Zl[r] for r in range(L)),np.zeros((d,d),complex))
rate_dn=0.31; rate_up=0.09; rate_sum=rate_dn+rate_up
jumps=[(rate_dn,Fdown[r]) for r in range(L)]+[(rate_up,Fup[r]) for r in range(L)]

def Ldag(A,jumps_=jumps):
    o=1j*comm(H,A)
    for rate,F in jumps_:
        G=dag(F)@F
        o += rate*(dag(F)@A@F-0.5*(G@A+A@G))
    return o

def Lsch(rho,jumps_=jumps):
    out=-1j*comm(H,rho)
    for rate,F in jumps_:
        G=dag(F)@F
        out += rate*(F@rho@dag(F)-0.5*(G@rho+rho@G))
    return out

# exact full-rank product stationary density in six physical qubits
beta=0.37
rho_thermal=expm(-beta*H);rho_thermal/=np.trace(rho_thermal)
z_star=(rate_dn-rate_up)/rate_sum
sigma=rho_thermal.copy()
for r in range(L): sigma=sigma@(np.eye(d)+z_star*Zg[r])
sigma=(sigma+dag(sigma))/2
assert abs(np.trace(sigma)-1)<1e-12
sigma_min=float(np.linalg.eigvalsh(sigma)[0])
assert sigma_min>0
stationary_error=hs(Lsch(sigma))
unital_defect=hs(Lsch(np.eye(d)))
assert stationary_error<1e-11 and unital_defect>0.01

# All-state conserved logical H (not just the invariant state)
energy_drift_norm=hs(Ldag(H))
assert energy_drift_norm<1e-12

# Nontrivial arbitrary Hermitian A for the exact sigma-weighted carré du champ identity
A=H + 0.29*Xg[0] + 0.11*Xl[1]
A=(A+dag(A))/2
lhs=-2*np.real(np.trace(sigma@A@Ldag(A)))
rhs=sum(rate*np.real(np.trace(sigma@dag(comm(F,A))@comm(F,A))) for rate,F in jumps)
square_identity_error=hs(Ldag(A@A) - Ldag(A)@A-A@Ldag(A)-sum((rate*dag(comm(F,A))@comm(F,A) for rate,F in jumps),np.zeros((d,d),complex)))
assert abs(lhs-rhs)<1e-10 and square_identity_error<1e-10

# Exact damped gauge Z expectation for arbitrary initial state (not product-assumed).
rng=np.random.default_rng(191126)
v=rng.normal(size=d)+1j*rng.normal(size=d); v/=np.linalg.norm(v)
rho=np.outer(v,v.conj())

def generator_matrix(jumps_):
    Is=identity(d,dtype=complex,format='csc')
    h=csc_matrix(H)
    S=-1j*(spkron(Is,h,format='csc')-spkron(h.T,Is,format='csc'))
    for rate,F in jumps_:
        f=csc_matrix(F); G=f.getH()@f
        S+=rate*(spkron(f.conjugate(),f,format='csc')-0.5*spkron(Is,G,format='csc')-0.5*spkron(G.T,Is,format='csc'))
    return S

s=generator_matrix(jumps)
t=0.62
rho_t=expm_multiply(s*t,rho.reshape(-1,order='F')).reshape((d,d),order='F')
energy_initial=float(np.real(np.trace(rho@H)))
energy_final=float(np.real(np.trace(rho_t@H)))
energy_time_error=abs(energy_final-energy_initial)
gauge_z0=float(np.real(np.trace(rho@Zg[0])))
gauge_z_exact=z_star+(gauge_z0-z_star)*np.exp(-rate_sum*t)
gauge_z_num=float(np.real(np.trace(rho_t@Zg[0])))
gauge_relax_error=abs(gauge_z_exact-gauge_z_num)

# Logical transverse spin evolves under H even if initially entangled with gauge.
Xt=expm(-1j*H*t)
x_logical_exact=float(np.real(np.trace(rho@dag(Xt)@Xl[0]@Xt)))
x_logical_num=float(np.real(np.trace(rho_t@Xl[0])))
logical_error=abs(x_logical_num-x_logical_exact)
assert energy_time_error<5e-10 and gauge_relax_error<5e-10 and logical_error<5e-10

# Exact one- and two-cycle gauge Floquet holonomy under theta(t+T)=theta(t)+pi.
omega=24.0; T=2*np.pi/omega
K_g=sum(((np.eye(d)-Zg[r])/2 for r in range(L)),np.zeros((d,d),complex))
M=np.eye(d,dtype=complex)
for zz in Zg: M=M@zz
U1=M@expm(-1j*T*H)
U2=U1@U1
floquet_one_cycle_frame_error=hs(expm(-1j*np.pi*K_g)-M)
floquet_two_cycle_error=hs(U2-expm(-2j*T*H))
assert floquet_one_cycle_frame_error<1e-10 and floquet_two_cycle_error<1e-10

# Independent local symmetry-breaking unital dephasing on logical qubit in addition to nonunital gauge channels.
kappa=0.13
D=Xl[0]
breaking=Ldag(H, jumps_=[(kappa,D)]) - 1j*comm(H,H)
zero=np.zeros(d,dtype=complex);zero[0]=1
rho_zero=np.outer(zero,zero.conj())
leak_actual=float(np.real(np.trace(rho_zero@breaking)))
leak_exact=-2*kappa*(h+2*J)
assert abs(leak_actual-leak_exact)<1e-11

# Exact adjoint gauge semigroup spectral parameters
out=dict(version='R8',L=L,dim=d,parameters=dict(J=J,g=g,h=h,beta=beta,gamma_down=rate_dn,gamma_up=rate_up,spin_break_rate=kappa,t=t),
         full_rank_stationary_min_eigenvalue=sigma_min,stationary_residual=stationary_error,
         nonunital_L_identity_fro=unital_defect,energy_adjoint_fro=energy_drift_norm,
         weighted_dirichlet_lhs=float(lhs),weighted_dirichlet_rhs=float(rhs),
         weighted_dirichlet_error=abs(float(lhs-rhs)),operator_square_identity_error=square_identity_error,
         energy_stability_time_error=energy_time_error,gauge_Z_exact=gauge_z_exact,
         gauge_Z_direct=gauge_z_num,gauge_relaxation_error=gauge_relax_error,
         logical_X_direct=x_logical_num,logical_X_exact=x_logical_exact,logical_X_error=logical_error,
         broken_channel_initial_energy_slope=leak_actual,broken_channel_exact_slope=leak_exact,
         broken_channel_density_slope=leak_exact/L,
         floquet_one_cycle_frame_error=floquet_one_cycle_frame_error,
         floquet_two_cycle_error=floquet_two_cycle_error,
         judge='PASS')
(ROOT/'results'/'verification_r8.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(out,indent=2))
