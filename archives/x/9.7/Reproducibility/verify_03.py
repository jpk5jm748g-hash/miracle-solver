#!/usr/bin/env python3
"""R42 deterministic controlled-model computations.
The same inherited R41 Euclidean-torus basis is used for Coulomb,
finite-box electrostatics, and the Euclidean kinetic Galerkin matrix.
All results are a chosen benchmark geometry, NOT a certificate of a device.
"""
import json, math, time
from pathlib import Path
import numpy as np
from scipy.special import j1, jvp, jn_zeros
from scipy.linalg import expm
from scipy.constants import hbar, electron_mass as me, proton_mass as mp, elementary_charge as e, epsilon_0, mu_0, c, pi
from numpy.polynomial.legendre import leggauss
ROOT=Path(__file__).resolve().parent
j11=float(jn_zeros(1,1)[0]); k_e=1/(4*pi*epsilon_0); aB=hbar*hbar/(me*k_e*e*e)
R=20.; s=1.; sigma=.01; L=30.; B=10  # max Fourier difference
KMAX=5

def torus(nr, nphi, ntheta):
    nodes,weights=leggauss(nr)
    r=(nodes+1)/2; wr=weights/2
    phi=2*pi*np.arange(nphi)/nphi; theta=2*pi*np.arange(ntheta)/ntheta
    rr=r[:,None,None]; pp=phi[None,:,None]; tt=theta[None,None,:]
    chi=pp-tt/2
    rho=R+rr*np.cos(chi)
    xx=rho*np.cos(tt); yy=rho*np.sin(tt); zz=rr*np.sin(chi)
    g=j1(j11*rr)*np.cos(pp)
    gr=j11*jvp(1,j11*rr)*np.cos(pp)
    gp=-j1(j11*rr)*np.sin(pp)
    norm=pi*sum((wr*r*j1(j11*r)**2).tolist())
    # weights for integration r dr dphi dtheta/(2pi) / norm
    w= (wr*r)[:,None,None]*(2*pi/nphi)/norm
    # difference of the two actually distinct local Coulomb potentials
    dp=np.sqrt((xx-s)**2+yy**2+zz**2)
    dm=np.sqrt((xx+s)**2+yy**2+zz**2)
    # sigma-proton wavepackets yield erf(d/(sqrt(2)sigma))/d; here d/sigma>=1800,
    # whose relative Gaussian correction is strictly below exp(-1e6) for torus points.
    dU=-(1/dp-1/dm)
    knorm=np.sqrt(2)*pi/(2*L)
    # Exact three-dimensional Laplace solution for smooth prescribed face voltages:
    # x=+-L: \mp V cos(pi*y/2L)cos(pi*z/2L), four side faces grounded.
    phi_box=-np.sinh(knorm*xx)/np.sinh(knorm*L)*np.cos(pi*yy/(2*L))*np.cos(pi*zz/(2*L))
    # 3D Euclidean kinetic quadratic form in twisted coordinates
    rho_r=np.cos(chi); rho_p=-rr*np.sin(chi)
    Ar=gr-.5*rho_r*g/rho
    Ap=gp-.5*rho_p*g/rho
    base=Ar**2+Ap**2/rr**2
    t0=g*g/rho**2
    t1=.25*gp*gp/rho**2
    t2=.5*g*gp/rho**2
    def coeff(arr):
        # coefficient at k is integral exp(-ik theta) arr(theta) dtheta/2pi
        vals=np.sum((w*arr),axis=(0,1)) / ntheta
        ff=np.fft.fft(vals)
        return {i:complex(ff[i%ntheta]) for i in range(-B,B+1)}
    cou=coeff(dU*g*g); elec=coeff(phi_box*g*g)
    b0=coeff(base); b1=coeff(t0); b2=coeff(t1); b3=coeff(t2)
    def kinet(m,n):
        d=m-n
        km=m+.5; kn=n+.5
        # integral exp(i(n-m) theta) -> Fourier coefficient at m-n
        return b0[d]+km*kn*b1[d]+b2[d]+1j*(kn-km)*b3[d]
    return cou,elec,kinet,{
        'norm_g2_disk':norm,
        'point_electrode_pair_flux_dimensionless':abs(cou[1]),
        'box_potential_harmonic_abs_per_V':abs(elec[1]),
        'box_potential_harmonic_conj_symmetry':abs(elec[-1]-np.conj(elec[1])),
        'coulomb_harmonic_conj_symmetry':abs(cou[-1]-np.conj(cou[1])),
        'K_kinetic_offdiag_minus1_0':abs(kinet(-1,0)),
        'K_kinetic_offdiag_1_0':abs(kinet(1,0)),
        'K_reference_angular_gap_units':2/R**2, # E1-E0 in K0=ħ²/(2ma²) units
    }

start=time.perf_counter()
run1=torus(36,48,128)
run2=torus(54,64,192)
coul,elec,kin,meta=run2
nu=abs(coul[1]); phi_amp=abs(elec[1])
assert abs(coul[0])<2e-5
assert abs(coul[2])<2e-5
assert np.max([abs(coul[i]-np.conj(coul[-i])) for i in range(1,B+1)])<1e-10
assert abs(nu-.002503913969709)<1e-11
assert abs(nu-abs(run1[0][1]))<1e-10
assert abs(phi_amp-abs(run1[1][1]))<1e-10
assert abs(kin(-1,0)-np.conj(kin(0,-1)))<1e-12
assert abs(kin(1,0)-np.conj(kin(0,1)))<1e-12
assert abs(elec[-1]-np.conj(elec[1]))<1e-12
assert abs(elec[-1])>0

# benchmark scale is transparent and *not* supplied by an existing manufactured trap
minor_a=1e-6
EC=k_e*e*e/minor_a
K0=hbar*hbar/(2*me*minor_a**2)
EC_over_K0=EC/K0
omega_ref=hbar/(me*(R*minor_a)**2)
T_pi4=pi*hbar/(2*nu*EC) # projected interaction conditional XZ coefficient nu/2
T_min=pi*hbar/(2*.001238653470511731*EC)
T_spread=2*mp*(sigma*minor_a)**2/hbar
freq_sigma=hbar/(2*mp*(sigma*minor_a)**2)/(2*pi)

def hmat(ncut):
    ms=np.arange(-ncut,ncut+1)
    nn=len(ms)
    kval=np.zeros((nn,nn),complex); dval=np.zeros((nn,nn),complex)
    for i,m in enumerate(ms):
        for j,n in enumerate(ms):
            kval[i,j]=kin(int(m),int(n))
            dval[i,j]=coul.get(int(m-n),0)
    assert np.linalg.norm(kval-kval.conj().T)<1e-9
    assert np.linalg.norm(dval-dval.conj().T)<1e-9
    # D is Uplus-Uminus in units of EC; common U avg removed by perfect correction (optimistic)
    meanK=(kval[ms.tolist().index(0),ms.tolist().index(0)]).real
    kval=kval-np.eye(nn)*meanK
    return ms,kval,dval

def output_one(ncut):
    ms,k,D=hmat(ncut)
    H=(K0/EC)*k +.5*D
    tau=T_pi4*EC/hbar
    U=expm(-1j*H*tau)
    psi=U[:,np.where(ms==0)[0][0]]
    pto=float(abs(psi[ms==1][0])**2)
    pwrong=float(abs(psi[ms==-1][0])**2)
    pout=float(1-np.sum(abs(psi[np.isin(ms,[0,1])])**2))
    return {'ncut':ncut,'P_target_1':pto,'P_wrong_minus1':pwrong,
        'P_full_offband':pout,'P_total':float(sum(abs(psi)**2)),
        'D_coulomb_k1':nu,'K_prefactor':K0/EC}
gates=[output_one(x) for x in [2,3,5]]
assert all(abs(g['P_total']-1)<1e-10 for g in gates)

# Calculate normalized global electrostatic finite-box capacitance of exact BVP;
# metal faces would require a smooth graded boundary-voltage pattern, not 2 equipotential electrodes.
kappa=pi/(np.sqrt(2)*L*minor_a)
physical_L=L*minor_a
Ceff=2*epsilon_0*kappa/np.tanh(kappa*physical_L)*physical_L**2
f_drive=1e9; omega=2*pi*f_drive
P_50ohm=0.5*50*(omega*Ceff*1.0)**2  # reference feeding series 50 ohm at Vface peak=1V
eta_ret=(omega*physical_L/c)**2
# localized driven Hertzian source (two Gaussian endpoint charges + integral wire current, exact Maxwell)
d=3*minor_a; Q0=e
P_dipole=omega**4*(2*d*Q0)**2/(12*pi*epsilon_0*c**3)
# physically assumed copper one-wire approximation, not boundary EM current distribution
wire_radius=.1*minor_a
sigma_cu_reference=5.8e7
R_wire=(2*d)/(sigma_cu_reference*pi*wire_radius**2)
P_wire=0.5*R_wire*(omega*Q0)**2
skin_depth=np.sqrt(2/(mu_0*sigma_cu_reference*omega))

# A *reduced* 12-pulse, three-pair six-syndrome benchmark with ancilla readout.
# It uses the same 3-level Coulomb Galerkin gate and perfect local Pauli/H and
# perfect ancilla reset/readout, so any error here is an optimistic gate obstruction.
ms,K3,D3=hmat(1) # {-1,0,1}
tau=T_pi4*EC/hbar
Hplus=(K0/EC)*K3 +.5*D3
Hminus=(K0/EC)*K3 -.5*D3
# Sign of nu: ideal primitive is exp[-i sign(nu) pi XZ/4]
sgn=np.sign(coul[1].real)
Uplus=expm(-1j*Hplus*tau); Uminus=expm(-1j*Hminus*tau)
Z=np.diag([1,-1]).astype(complex); X=np.array([[0,1],[1,0]],complex)
H2=(X+Z)/np.sqrt(2)
HL=np.eye(3,dtype=complex)
HL[np.ix_([1,2],[1,2])]=H2
ZL=np.eye(3,dtype=complex)
ZL[1,1]=1; ZL[2,2]=-1
# for actual generator sign sgn: U=exp[-i sgn pi/4 X_D Zc].
# apply H_D, then exp(+i sgn pi/4 Z_D) exp(+i sgn pi/4 Z_c) U, then ancilla H.
Uprimitive=np.zeros((6,6),complex)
for j in range(3):
    for anc in range(2):
        for i in range(3):
            for k in range(3):
                Uprimitive[2*i+anc,2*k+anc]=(Uplus if anc==0 else Uminus)[i,k]
pre=np.kron(HL,H2)
post=np.kron(HL,H2)
PL=np.diag([1, np.exp(1j*sgn*pi/4),np.exp(-1j*sgn*pi/4)]).astype(complex)
PC=np.diag([np.exp(1j*sgn*pi/4),np.exp(-1j*sgn*pi/4)]).astype(complex)
# Correction note: H_D exp(-i sgn*pi/4 XZ) H_D -> ZZ.
# CZ = phase exp(+i sgn*pi/4 Z_D) exp(+i sgn*pi/4 Zc) exp(-i sgn*pi/4 ZZ)
# For sgn=-1 this makes controlled -ZZ phase; CZ produced conjugate for sgn=-1? CZ is self inverse up to local signs: verify numerically.
Ugate=np.kron(np.eye(3),H2)@np.kron(PL,PC)@np.kron(HL,np.eye(2))@Uprimitive@np.kron(HL,np.eye(2))@np.kron(np.eye(3),H2)
# Numerically check logical subblock vs ideal CNOT, with any local sign phase correction on ancilla.
CNOT=np.eye(4,dtype=complex)
CNOT=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]],complex)
phys_idx=[2,3,4,5]
Lgate=Ugate[np.ix_(phys_idx,phys_idx)]
# Optimistic phase-calibration: avoid making gate worse by uncontrolled unimportant global phase.
cal_phase=np.angle(np.vdot(CNOT,Lgate))
Ugate*=np.exp(-1j*cal_phase)
calibration_norm=float(np.linalg.norm(Ugate[np.ix_(phys_idx,phys_idx)]-CNOT,2))

# tensors: data qutrits 0...5, common ancilla dimension2.
shape=(3,)*6+(2,)
state=np.zeros(shape,dtype=complex)
# 3 copies of Bell |00>+|11> /sqrt2 = data levels 1 and 2
for i in range(2**3):
    coords=[]
    for j in range(3):
        v=1+((i>>j)&1); coords.extend([v,v])
    state[tuple(coords)+(0,)]=2**(-1.5)
init=state.copy()

def apply_gate(state, op, target_axis):
    # op on qutrit target and last ancilla, return identical tensor structure
    perm=[target_axis,6]+[j for j in range(6) if j!=target_axis]
    tmp=np.transpose(state,perm).reshape(6,-1)
    tmp=op@tmp
    tmp=tmp.reshape((3,2)+(3,)*5)
    return np.transpose(tmp,np.argsort(perm))

def apply_local(state,unitary,target_axis):
    tmp=np.tensordot(unitary,state,axes=(1,target_axis))
    return np.moveaxis(tmp,0,target_axis)

# Self-test: ideal CNOT extension must return the three Bell pairs and all six + syndromes.
Uideal=np.eye(6,dtype=complex)
Uideal[4,4]=0;Uideal[5,5]=0;Uideal[4,5]=1;Uideal[5,4]=1
scheck=init.copy()
for idx,basis in enumerate(['Z','Z','Z','X','X','X']):
    axes=(2*(idx%3),2*(idx%3)+1)
    if basis=='X':
        for ix in axes: scheck=apply_local(scheck,HL,ix)
    for ix in axes: scheck=apply_gate(scheck,Uideal,ix)
    if basis=='X':
        for ix in axes: scheck=apply_local(scheck,HL,ix)
    assert np.linalg.norm(scheck[...,1])<1e-12
    scheck[...,1]=0
assert abs(np.vdot(init,scheck)-1)<1e-12

syndrome=[]
for basis in ['Z','Z','Z','X','X','X']:
    j=len(syndrome)%3
    axes=(2*j,2*j+1)
    if basis=='X':
        for k in axes: state=apply_local(state,HL,k)
    for k in axes: state=apply_gate(state,Ugate,k)
    if basis=='X':
        for k in axes: state=apply_local(state,HL,k)
    pn=np.sum(abs(state)**2,axis=tuple(range(6)))
    p0=float(pn[0].real); p1=float(pn[1].real)
    syndrome.append({'stabilizer':basis+str(j+1),'joint_plus_probability':p0,
                     'joint_minus_probability':p1})
    # retain + outcome and reset the ancilla after idealized measurement
    state[...,1]=0
p_allplus=float(np.sum(abs(state)**2))
proj_data=np.abs(state[1:3,1:3,1:3,1:3,1:3,1:3,0])**2
p_unleaked_allplus=float(np.sum(proj_data))
# Bell code recovery check across all 6 data logic modes
bell_amp=np.vdot(init,state)
bell_survival=float(abs(bell_amp)**2)
assert p_allplus>=p_unleaked_allplus>=bell_survival-1e-12

# Rigorous model-independent composition certificate requires independent calibrated errors.
# For 6 stabilizers, 12 entanglers + 12 logical Hadamards + 6 prep + 6 readouts.
num_gates=12; num_H=12; num_init=6; num_m=6

result={
 'model':'Inherited R41 electronic torus states, exact finite-box Laplace field, point/near-point proton Coulomb and Euclidean kinetic Galerkin + separate localized Maxwell dipole',
 'status':'Fully numerical for disclosed benchmarks only; no physical 6-stabilizer certificate',
 'geometry_dimensionless':{'R/a':R,'s/a':s,'sigma_proton/a':sigma,'finite_box_half_side/a':L,
    'electrode_dipole_half_length/a':d/minor_a,'electrode_wire_radius/a':wire_radius/minor_a},
 'scales':{'a_m':minor_a,'bohr_radius_m':aB,'Coulomb_unit_J':EC,'kinetic_unit_J':K0,
   'ratio_Coulomb_to_kinetic':EC_over_K0,'omega_ref_rad_s':omega_ref,
   'nu_dimensionless_exact_quadrature':nu,'nu_lower_from_R41':.001238653470511731,
   't_projected_pi_over4_s':T_pi4,'t_R41_upper_bound_on_pi_over4_s':T_min,
   'free_proton_packet_spread_time_s':T_spread,'required_harmonic_frequency_std_rad_s':hbar/(2*mp*(sigma*minor_a)**2),
   'required_harmonic_frequency_std_Hz':freq_sigma,
   'projected_rate_to_ref_gap_actual':nu*EC/(hbar*omega_ref),
   'projected_rate_to_ref_gap_lower':.001238653470511731*EC/(hbar*omega_ref),
   'ref_frequency_gate_phase':omega_ref*T_pi4},
 'quadrature_coarse':run1[3],'quadrature_refined':meta,
 'coulomb_harmonics_k0_6':{str(k):[coul[k].real,coul[k].imag] for k in range(7)},
 'box_harmonics_k0_6':{str(k):[elec[k].real,elec[k].imag] for k in range(7)},
 'gate_truncation_comparison':gates,
 'three_level_benchmark':{'logical_subblock_op_norm_error':calibration_norm,
   'six_syndrome_conditional_plus_history':syndrome,
   'all_plus_probability':p_allplus,
   'all_plus_and_no_data_leak':p_unleaked_allplus,
   'ideal_target_bell_survival':bell_survival,
   'ideal_bell_survival_conditional_all_plus':bell_survival/p_allplus if p_allplus else None},
 'finite_3D_box':{'exact_electrostatic_BVP':'harmonic, Dirichlet x=+-L with graded coscos voltage and zero side faces',
   'effective_boundary_capacitance_F':Ceff,
   'reference_50ohm_1GHz_1V_feed_loss_W':P_50ohm,
   'retardation_parameter_omegaL_over_c_squared':eta_ret},
 'finite_AC_electrode_dipole':{'current_and_charge_continuity':'exact for prescribed smooth paired endpoint charges and the associated current tube; conductor self-consistency not established',
   'harmonic_freq_Hz':f_drive,'assumed_charge_peak_C':Q0,
   'dipole_radiated_power_leading_W':P_dipole,
   'illustrative_bulk_wire_ohms':R_wire,
   'illustrative_ohmic_wire_only_W':P_wire,
   'Cu_sigma_assumed_S_m':sigma_cu_reference,
   'copper_skin_depth_m':skin_depth},
 'composition_ledger':{'entanglers':num_gates,'Hadamards':num_H,'prep':num_init,'readout':num_m,
   'condition_for_certified_failure_probability_bound':'12 eps_gate + 12 eps_H + 6 eps_prep + 6 eps_read <1, provided eps are uniform trace-distance / diamond suitable channel errors'},
 'runtime_seconds':time.perf_counter()-start,
}
(ROOT/'verification_04.json').write_text(json.dumps(result,indent=2,ensure_ascii=False))
print(json.dumps({
 'nu':nu,'box_k1':[elec[1].real,elec[1].imag],'Koff':meta['K_kinetic_offdiag_minus1_0'],
 'gate':gates,'allplus':p_allplus,'bell_survival':bell_survival,
 'calibration':calibration_norm,'Ceff_F':Ceff,'feed_W':P_50ohm,'P_rad_W':P_dipole,'P_wire_W':P_wire,
 'T_ent_s':T_pi4,'timing_s':result['runtime_seconds']
},indent=2))
