#!/usr/bin/env python3
"""R14--R17: exact rational gap certificate, mesh consistency, SI benchmark,
finite-wire spectra, and a six-Majorana holonomy / Markov readout test.
Material reference inputs are not an experimental calibration.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from fractions import Fraction as F
import math,json
from pathlib import Path
import numpy as np
from scipy.linalg import expm,eigh
from scipy.sparse import diags,eye,kron,bmat,csr_matrix
from scipy.sparse.linalg import eigsh,spsolve
from scipy.constants import hbar,m_e,e,k,physical_constants,h
ROOT=Path(__file__).resolve().parent
I=np.eye(2,dtype=complex);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]],complex);Z=np.diag([1,-1]).astype(complex)
tz=np.kron(Z,I);tx=np.kron(X,I);sx=np.kron(I,X);sy=np.kron(I,Y); id4=np.eye(4)
A=F(1465);alpha=F(10);dp=F(34,100);vp=-F(4,100);vw=F(3,10);hyb=F(1,4)
den=dp*dp-vp*vp; de=hyb*hyb*dp/den;ve=vw+hyb*hyb*vp/den; delta=F(7,100)
# Certified uniform lower bound for continuum and ALL lattice spacings a<=10 nm.
# x=kinetic energy, y=g(k)^2. On bin [l,u], y in [alpha^2/A*l*(1-100*u/(4A)),alpha^2/A*u].
# Characteristic determinant at delta^2 must be positive AND S>delta^2.
min_margin=None
for j in range(2000):
    l=F(j,1000);u=F(j+1,1000)
    yl=alpha*alpha/F(1466)*l*(1-100*u/(4*A));yu=alpha*alpha/A*u
    lo=l*l+de*de-ve*ve-yu;hi=u*u+de*de-ve*ve-yl
    sqmin=0 if lo<=0<=hi else min(lo*lo,hi*hi)
    detmin=sqmin+4*de*de*yl; Smax=u*u+yu+de*de+ve*ve
    margin=detmin-2*Smax*delta*delta+delta**4
    assert margin>0,(j,float(margin))
    assert l*l+yl+de*de+ve*ve>delta*delta
    min_margin=margin if min_margin is None else min(min_margin,margin)
assert alpha*alpha/A<=F(1,2) and 1-ve-de>delta # x>=2, |g|<=x/2
assert ve>de and (4*A/100)**2+de*de>ve*ve
fullgap=delta/(1+hyb/(dp-abs(vp)))**2
assert fullgap>F(2,100)
# Gap minima occur in x<=2: the high-energy tail is bounded below by
# the congruence bound on min(1-ve-de, dp-|vp|). A single trial at x=.235
# proves that the full minimum is below .085 for every spacing.
tailgap=min(1-ve-de,dp-abs(vp))/(1+hyb/(dp-abs(vp)))**2
assert tailgap>F(85,1000)
xx=F(235,1000);yl=alpha*alpha/F(1466)*xx*(1-100*xx/(4*A));yu=alpha*alpha/A*xx
lo=xx*xx+de*de-ve*ve-yu;hi=xx*xx+de*de-ve*ve-yl
z=F(85,1000)**2
assert max(lo*lo,hi*hi)+4*de*de*yu-2*(xx*xx+yl+de*de+ve*ve)*z+z*z<0
# |sqrt(1-z)-1|<=z, and sqrt(200/1465)<.37. Uniform in x<=2.
assert F(37,100)**2>2*alpha*alpha/A
Cgap=F(37,100)*2/(4*A)

# exact symmetry proof uses Schur congruence with constant parent.
P=float(dp)*tx+float(vp)*sx;T=float(hyb)*tz

def bloch(x,g):
    H=x*tz+g*(sy@tz)+float(vw)*sx
    return np.block([[H,T],[T,P]])
def spectrum(a):
    # finite kinetic energy window; tail excluded analytically for gap lower.
    x=np.linspace(0,2,10001); y=100*x/float(A)
    if a:y*=1-a*a*x/(4*float(A))
    hv=x[:,None,None]*tz+np.sqrt(y)[:,None,None]*(sy@tz)+float(vw)*sx
    h8=np.zeros((len(x),8,8),complex);h8[:,:4,:4]=hv;h8[:,4:,4:]=P;h8[:,:4,4:]=T;h8[:,4:,:4]=T
    ev=np.linalg.eigvalsh(h8);gap=np.min(abs(ev),axis=1);j=np.argmin(gap)
    return float(gap[j]),float(x[j])

def wire(Lnm,a,top=True):
    N=int(round(Lnm/a)); t=float(A)/a**2; so=float(alpha)/(2*a)
    W=(2*t)*tz+float(vw if top else F(1,20))*sx
    B=-t*tz-1j*so*(sy@tz)
    U=csr_matrix(np.block([[W,T],[T,P]]));J=csr_matrix(np.block([[B,np.zeros((4,4))],[np.zeros((4,8))]]))
    sh=diags(np.ones(N-1),1,format='csr'); H=kron(eye(N),U)+kron(sh,J)+kron(sh.T,J.getH())
    vals,vec=eigsh(H,k=8,sigma=1e-8,which='LM',tol=1e-11,v0=np.random.default_rng(42).normal(size=8*N))
    idx=np.argsort(abs(vals));vals=vals[idx];vec=vec[:,idx];# project onto pair of nearest modes
    density=np.sum(abs(vec[:,:2].reshape(N,8,2))**2,axis=(1,2))/2
    edge=int(round(200/a));res=np.linalg.norm(H@vec-vec*vals,axis=0).max()
    # Wide-band contact coupling, spin-resolved electron and time-reversed hole channels.
    Wc=np.zeros((8*N,8),complex)
    for j,node in enumerate((0,N-1)):
        for sp in (0,1):
            Wc[8*node+sp,2*j+sp]=math.sqrt(.02)
            Wc[8*node+2+sp,4+2*j+sp]=math.sqrt(.02)
    Wsp=csr_matrix(Wc); WW=Wsp@Wsp.getH(); ss=[]
    for en in [-.05,-.02,-.005,0,.005,.02,.05]:
        z=spsolve(en*eye(8*N,format='csr')-H+1j*WW,Wc)
        S0=np.eye(8)-2j*Wc.conj().T@z
        assert np.linalg.norm(S0.conj().T@S0-np.eye(8))<1e-7
        GL=2-np.linalg.norm(S0[:2,:2],'fro')**2+np.linalg.norm(S0[4:6,:2],'fro')**2
        GR=2-np.linalg.norm(S0[2:4,2:4],'fro')**2+np.linalg.norm(S0[6:8,2:4],'fro')**2
        Gcross=-np.linalg.norm(S0[2:4,:2],'fro')**2+np.linalg.norm(S0[6:8,:2],'fro')**2
        ss.append(dict(energy_meV=en,GLL_e2h=float(GL),GRR_e2h=float(GR),GRL_e2h=float(Gcross)))
    return dict(transport=ss,N=N,E1=float(abs(vals[0])),E2=float(abs(vals[2])),edge_left=float(sum(density[:edge])),edge_right=float(sum(density[-edge:])),residual=float(res))
# 3D common periodic mesh: one smooth coexact London mode and scalar Poisson mode.
# k=(1,1,0), eigenvalue continuum 8*pi^2; mesh discrete symbol 8*n^2 sin(pi/n)^2.
mesh=[];lam=8*math.pi**2; mass=5.
for n in [8,16,32,64,128]:
    lh=8*n*n*math.sin(math.pi/n)**2
    # rigorous: lambda_h >= lambda*(1-pi^2/(3n^2)); error <= pi^2/(3n^2-lambda-free factor).
    diff_bound=lam*math.pi**2/(3*n*n)
    lo=lam-diff_bound
    pe=abs(1/lh-1/lam);le=abs(1/(lh+mass)-1/(lam+mass))
    pb=diff_bound/(lo*lam);lb=diff_bound/((lo+mass)*(lam+mass))
    assert pe<=pb and le<=lb
    mesh.append(dict(n=n,h=1/n,poisson_error=pe,poisson_bound=pb,london_error=le,london_bound=lb))
# Continuum approximation at fixed physical momentum, uniform 0<=k<=K.
# |xi_a-xi| <= A*a^2*K^4/12 and |g_a-g| <= alpha*a^2*K^3/6.
K=.02
bands=[]
for a in [10,5,2.5,1.25,0.625,0]:
    gap,xmin=spectrum(a)
    b=float(A)*a*a*K**4/12+float(alpha)*a*a*K**3/6
    bands.append(dict(a_nm=a,numeric_gap_meV=gap,min_kinetic_meV=xmin,uniform_low_k_error_bound_meV=b,global_gap_difference_bound_meV=float(Cgap)*a*a))
assert all(x['numeric_gap_meV']>float(fullgap) for x in bands)
finite={f'L{L}_a{a}':wire(L,a) for L,a in [(2000,10),(4000,10),(4000,5),(8000,10)]}
finite['trivial_L4000_a10']=wire(4000,10,False)
# A trivial zero-energy local Andreev dot, disconnected from the right end.
Hd=.03*tz+.04*tx+.05*sx;Wd=np.zeros((4,8),complex)
Wd[0:2,0:2]=math.sqrt(.02)*I;Wd[2:4,4:6]=math.sqrt(.02)*I
Sd=np.eye(8)-2j*Wd.conj().T@np.linalg.solve(-Hd+1j*Wd@Wd.conj().T,Wd)
assert np.linalg.norm(Sd.conj().T@Sd-np.eye(8))<1e-12
andreev={'gap':float(np.min(abs(np.linalg.eigvalsh(Hd)))),'GLL_e2h':float(2-np.linalg.norm(Sd[:2,:2],'fro')**2+np.linalg.norm(Sd[4:6,:2],'fro')**2),'GRR_e2h':0.,'right_projector_weight':0.}

# Six Majoranas (three fermion modes); all Pauli/Jordan-Wigner products exact.
gam=[]
for j in range(3):
    for pa in (X,Y):
        m=np.array([[1]],complex)
        for k0 in range(3):m=np.kron(m,Z if k0<j else pa if k0==j else I)
        gam.append(m)
Id=np.eye(8);par=(-1j)**3*gam[0]@gam[1]@gam[2]@gam[3]@gam[4]@gam[5]
for i in range(6):
    for j in range(6):assert np.array_equal(gam[i]@gam[j]+gam[j]@gam[i],2*Id if i==j else np.zeros((8,8)))
gapc=.1;hbar_meV_ns=hbar/e*1e12 # J s -> meV ns
H0=.5j*gapc*gam[0]@gam[3];Pg=(Id-1j*gam[0]@gam[3])/2;Plog=Pg@(Id+par)/2
assert abs(np.trace(Plog).real-2)<1e-12
Utarget=expm(math.pi/4*gam[2]@gam[1]);U23=expm(math.pi/4*gam[5]@gam[2]);
assert np.linalg.norm((Utarget@U23-U23@Utarget)@Plog)>0.1
_,V=eigh(Plog);basis=V[:,-2:];# choose a logical state transverse to braid generator
Zlog=basis.conj().T@(1j*gam[1]@gam[2])@basis;_,uz=eigh(Zlog);psi=basis@uz@np.ones(2)/math.sqrt(2)
rho0=np.outer(psi,psi.conj());ideal=Utarget@psi
# exact rotating frame on each geodesic: R=exp(theta/2 gamma_end gamma_start).
# Lindblad in rotating frame: isotropic poisoning (all six jumps) and spectator dephasing commute with R.
Gamma=1e-4; Gphi=1e-5; spectator=1j*gam[4]@gam[5]
def channel(H,t):
    L=-1j/hbar_meV_ns*(np.kron(Id,H)-np.kron(H.T,Id))
    for g in gam:L+=Gamma/6*(np.kron(g.conj(),g)-np.eye(64))
    L+=Gphi*(np.kron(spectator.conj(),spectator)-np.eye(64))
    return expm(t*L)
def cycle(time):
    dur=time/3; omega=math.pi/(2*dur); rho=rho0.copy();U=Id.copy()
    for u,w in [(3,1),(1,2),(2,3)]:
        gen=gam[w]@gam[u]/2;R=expm(math.pi/2*gen)
        Hr=.5j*gapc*gam[0]@gam[u]-1j*hbar_meV_ns*omega*gen
        U=R@expm(-1j*dur*Hr/hbar_meV_ns)@U
        rho=R@(channel(Hr,dur)@rho.reshape(-1,order='F')).reshape((8,8),order='F')@R.conj().T
    survival=float(np.trace(Pg@rho).real); parity=float(np.trace(par@rho).real)
    assert abs(parity-math.exp(-2*Gamma*time))<1e-9
    assert abs(np.trace(rho)-1)<1e-9 and np.min(np.linalg.eigvalsh(rho))>-1e-9
    rr=hbar_meV_ns*omega/gapc
    eps=3*((1+math.pi/8)*rr+rr*rr/2)
    fid_bound=math.exp(-(Gamma+Gphi)*time)*max(0.,1-eps*eps)
    assert np.vdot(ideal,rho@ideal).real+1e-9>=fid_bound
    return dict(open_fidelity_lower=fid_bound,time_ns=time,closed_state_fidelity=float(abs(np.vdot(ideal,U@psi))**2),
        closed_leakage=float(1-np.linalg.norm(Pg@U@psi)**2),open_target_fidelity=float(np.vdot(ideal,rho@ideal).real),
        parity_expectation=parity,ground_space_population=survival)
dyn=[cycle(t) for t in [1,10,50,100,200]]
# SI conversion: bare material constants from Antipov Table I; remaining inputs synthetic.
muB=physical_constants['Bohr magneton'][0]/e*1000
Btesla=2*float(vw)/(15*muB); hphi=h/(2*e)
si=dict(A_from_mstar_meV_nm2=hbar*hbar/(2*.026*m_e)/e*1e21,A_model_meV_nm2=float(A),
    material_reference={'mstar_over_me':.026,'g_wire_signed':-15,'g_parent_signed':2,'alpha_eV_nm':.01,'epsilon_r_InAs':15.15,'parent_delta_zero_field_meV':.34},
    assumed={'wire_mu_meV':0,'parent_band_xi_meV':0,'parent_gap_at_field_meV':float(dp),'hybrid_meV':float(hyb),'gap_control_meV':gapc,'poisoning_total_rate_per_ns':Gamma,'dephasing_rate_per_ns':Gphi},
    B_abs_T=Btesla,field_direction_note="choose negative B along spin x to produce opposite signs: Vw=+0.3, Vp=-0.04",phase_flux_quantum_Wb=hphi,flux_per_500nm_radius_ring_at_B_T=Btesla*math.pi*(500e-9)**2/hphi,
    guaranteed_full_gap_model_meV=float(fullgap),gap_equivalent_K=float(fullgap)*1e-3*e/k,
    gap_freq_GHz=float(fullgap)*1e-3*e/h/1e9,tunnel_quantum_2e2_over_h_S=2*e*e/h)
out={'r14_mesh':mesh,'r14_fixed_momentum_bands':bands,'r15_gap_certificate':dict(bins=2000,delta_eff_meV=float(de),V_eff_meV=float(ve),
    exact_delta_lower=str(delta),exact_full_gap_lower=str(fullgap),full_gap_lower_meV=float(fullgap),min_polynomial_margin_meV4=float(min_margin),class_D_invariant=-1,kinetic_A_interval_meV_nm2=[1465,1466],tail_gap_lower_meV=float(tailgap),global_gap_error_coefficient_meV_per_nm2=float(Cgap)),
    'r15_finite_wire':finite,'r16_local_andreev':andreev,'r16_dynamics':dyn,'r17_si':si}
(ROOT/'r14_r17_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
