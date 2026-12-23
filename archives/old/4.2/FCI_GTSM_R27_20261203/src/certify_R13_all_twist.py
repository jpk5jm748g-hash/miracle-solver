#!/usr/bin/env python3
"""R13 independent full-Fock diagnostics for all-flux LSM triplet and local Kubo.
All thermodynamic statements follow from separate CAR proofs, not ED.
"""
import json, math
from pathlib import Path
import numpy as np
from ed_fci import fock_hamiltonian
from certify_R12_spectral_filter import signed_translation

Lx,Ly,N = 3,2,2
M=Lx*Ly

def fock_diagonal(states,theta_x,theta_y):
    ans=[]
    for mask in states:
        sx=sy=0
        for j in range(2*M):
            if mask>>j & 1:
                site=j//2
                sx+=site%Lx
                sy+=site//Lx
        ans.append(np.exp(-1j*(theta_x*sx/Lx+theta_y*sy/Ly)))
    return np.array(ans)

def check_twist(theta_x,theta_y):
    H,states,_=fock_hamiltonian(Lx,Ly,N,2.,1.,theta_x,theta_y,return_aux=True)
    D=fock_diagonal(states,theta_x,theta_y)
    H_uniform=(D[:,None]*H.toarray())*D.conj()[None,:]
    T=signed_translation(Lx,Ly,states)
    gauge_err=float(np.linalg.norm(T@H_uniform-H_uniform@T,ord='fro'))
    assert gauge_err<1e-11, gauge_err
    e,V=np.linalg.eigh(H_uniform)
    assert e[1]-e[0]>1e-6  # just the chosen finite diagnostic points
    g=V[:,0]
    trans_char=np.vdot(g,T@g)
    assert abs(abs(trans_char)-1)<1e-9
    X=np.array([sum((j//2)%Lx for j in range(2*M) if mask>>j & 1) for mask in states])
    twists={s:np.exp(2j*math.pi*s*X/Lx)*g for s in (-1,0,1)}
    assert max(abs(np.vdot(twists[s],twists[t])) for s in (-1,0,1) for t in (-1,0,1) if s!=t)<1e-10
    shifts={str(s):float(np.vdot(twists[s],H_uniform@twists[s]).real-e[0]) for s in (-1,0,1)}
    analytic=2*(1-math.cos(2*math.pi/Lx))*M
    assert max(shifts.values())<analytic+1e-10
    assert e[2]-e[0]<=analytic+1e-9
    # all-twist spectral projection in momentum sectors, with eta>eps.
    eta=2.7  # diagnostic window; finite ED measured moments < eta (not uniform theorem eta > epsilon)
    assert max(shifts.values())<eta
    included=e<=(e[0]+eta+1e-12)
    Q=V[:,included]@V[:,included].conj().T
    Xis=[]
    for s in (-1,0,1):
        v=Q@twists[s]; v/=np.linalg.norm(v); Xis.append(v)
    G=np.column_stack(Xis)
    assert np.linalg.norm(G.conj().T@G-np.eye(3))<1e-9
    # exact three-site filter, for a generic single-site density
    a=np.diag([float(mask&1) for mask in states])
    B=sum(np.linalg.matrix_power(T,j)@a@np.linalg.matrix_power(T.conj().T,j) for j in range(3))/3
    comp=G.conj().T@B@G
    off=comp-np.diag(np.diag(comp))
    assert np.max(np.abs(off))<1e-10
    # Unfiltered local code interface: exact translation Fourier structure factor.
    chars={s:float(np.angle(np.vdot(Xis[s+1],T@Xis[s+1]))) for s in (-1,0,1)}
    structure_checks=[]
    for si,s in enumerate((-1,0,1)):
        for ti,t in enumerate((-1,0,1)):
            if s==t: continue
            kappa=chars[s]-chars[t]
            Fourier=sum(np.exp(-1j*kappa*j)*np.linalg.matrix_power(T,j)@a@np.linalg.matrix_power(T.conj().T,j) for j in range(Lx))
            amplitude=np.vdot(Xis[si],a@Xis[ti])
            selected=np.vdot(Xis[si],Fourier@Xis[ti])/Lx
            assert abs(selected-amplitude)<2e-10
            structure=float(np.linalg.norm(Fourier@Xis[ti])**2/Lx)
            assert abs(amplitude) <= math.sqrt(structure/Lx)+1e-10
            structure_checks.append({'s':s,'t':t,'local_transition':float(abs(amplitude)),
                   'structure_factor':structure,'upper_bound':math.sqrt(structure/Lx),
                   'Fourier_selection_residual':float(abs(selected-amplitude))})
    return {'theta_x':theta_x,'theta_y':theta_y,'gauge_translation_error':gauge_err,
            'spectrum_first_four':[float(x) for x in e[:4]],
            'variational_energy_shifts':shifts,'R13_exact_bound_used':analytic,
            'spectral_window_eta_diagnostic':eta,'spectral_window_rank':int(np.count_nonzero(included)),
            'three_state_orthogonality_error':float(np.linalg.norm(G.conj().T@G-np.eye(3))),
            'filtered_off_diagonal':float(np.max(np.abs(off))), 'unfiltered_structure_factor_checks':structure_checks}

def test_curvature():
    # Original strong-coupling Hamiltonian in seam gauge at origin, unique ground.
    H=fock_hamiltonian(2,3,2,2.,1.).toarray()
    eig, V=np.linalg.eigh(H)
    gap=float(eig[1]-eig[0])
    assert gap>1.4
    # Current operators from symmetric differences, 2 step sizes for convergence.
    out={}
    for h in (0.0001,0.00005):
        X=(fock_hamiltonian(2,3,2,2.,1.,theta_x=h).toarray()-fock_hamiltonian(2,3,2,2.,1.,theta_x=-h).toarray())/(2*h)
        Y=(fock_hamiltonian(2,3,2,2.,1.,theta_y=h).toarray()-fock_hamiltonian(2,3,2,2.,1.,theta_y=-h).toarray())/(2*h)
        x=V.conj().T@X@V; y=V.conj().T@Y@V
        # i Tr P[d_x P,d_y P] = -2 Im <dx g|dy g>  from projector differential.
        # perturbation |dg> = sum_{n>0} |n> <n|dH|g>/(E0-En).
        overlap=sum(np.conj(x[j,0])*y[j,0]/(eig[j]-eig[0])**2 for j in range(1,len(eig)))
        curv=-2*float(np.imag(overlap))
        out[str(h)]=curv
    assert abs(out['0.0001']-out['5e-05'])<1e-6
    return {'ground_gap_origin':gap,'kubo_berry_curvature_numeric_seam_gauge':out,
            'analytic_collared_gap_for_s_le_0p1':'greater than 0.8',
            'analytic_collared_curvature_bound':'less than 18.75',
            'interpretation':'finite-twist local Berry/Kubo coefficient, NOT fractional quantization, NOT Chern number'}

if __name__=='__main__':
    points=[(0.0,0.0),(0.27,-0.44),(0.9,0.31),(-1.2,0.74),(1.91,-0.22)]
    data={'status':'PASS','scope':'U=2,V=1,nu=1/3 original Hamiltonian; full Fock ED diagnostics',
          'all_twist_points':[check_twist(*v) for v in points],
          'local_kubo':test_curvature(),
          'new_analytic_theorems':['all-flux pointwise q-plet energy width for uniform-gauge translation invariant H',
                                   'all-flux local spectral-window projection and filtered compression',
                                   'local resolvent Berry curvature bound on certified origin collar',
                                   'unfiltered local transition bounded by exactly measured translation Fourier structure factor'],
          'NOT_CLOSED':['uniform all-flux rank-three spectral gap','global rank-three Chern class','unfiltered local code','thermodynamic fractional Hall response']}
    dest=Path(__file__).resolve().parent.parent/'results'/'R13_all_twist.json'
    dest.write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps({'status':'PASS','checked_fluxes':len(points),'kubo':data['local_kubo'],'file':str(dest)},indent=2))
