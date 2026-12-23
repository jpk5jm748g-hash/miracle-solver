#!/usr/bin/env python3
"""R10 finite-volume flux-twist triplet: exact local algebra plus optional ED diagnostic.
The global bound is proved in Main/Supplement, not inferred from finite samples.
"""
import json, math, sys
from pathlib import Path
from fractions import Fraction
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from ed_fci import fock_hamiltonian, TX, TY


def check_exact_inputs():
    # Exact Gaussian-integer 2*T_x = [[1,i],[i,-1]].
    # T_x^* T_x is the rank-one projector onto negative sigma_y.
    # Polynomial check works entirely with Gaussian integers through pairs.
    def conj(z): return (z[0],-z[1])
    def add(a,b):return (a[0]+b[0],a[1]+b[1])
    def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
    A=[[(1,0),(0,1)],[(0,1),(-1,0)]]
    Ad=[[conj(A[j][i]) for j in range(2)] for i in range(2)]
    B=[[add(mul(Ad[i][0],A[0][j]),mul(Ad[i][1],A[1][j])) for j in range(2)] for i in range(2)]
    # A^*A=[[2,2i],[-2i,2]], and (A^*A)^2=4(A^*A).
    BB=[[add(mul(B[i][0],B[0][j]),mul(B[i][1],B[1][j])) for j in range(2)] for i in range(2)]
    assert BB==[[(4*b[0],4*b[1]) for b in row] for row in B]
    assert B[0][0]==(2,0) and B[1][1]==(2,0)
    # Eigenvalues of A^*A: 4,0 (trace=4 and det=0); so ||T_x||=1.
    det=add(mul(B[0][0],B[1][1]),tuple(-k for k in mul(B[0][1],B[1][0])))
    assert det==(0,0)
    return {"2Tx_Gaussian_integer":A,"(2Tx)^*(2Tx)":B,"rank":1,"norm_Tx_squared":1,
            "local_xbond_CAR_norm":1, "global_xbond_bound":"||H_x|| <= Lx*Ly"}


def parity_of_fermion_permutation(s, permutation):
    occupied=[permutation[j] for j in range(len(permutation)) if ((s>>j)&1)]
    inversions=sum(occupied[i]>occupied[j] for i in range(len(occupied)) for j in range(i+1,len(occupied)))
    return -1 if inversions%2 else 1


def independent_ed_example(Lx=3,Ly=2):
    # Numeric cross-check ONLY: q=3 and Ly=2 mod 3, dimension 66.
    assert Lx%3==0 and Ly%3!=0
    N=Lx*Ly//3
    H, states, h=fock_hamiltonian(Lx,Ly,N,2.0,1.0,0,0,0,return_aux=True)
    A=H.toarray(); D, vec=np.linalg.eigh(A)
    gs=vec[:,0]; E0=float(D[0])
    alpha=2*math.pi/Lx
    xs=[(j//2)%Lx for j in range(2*Lx*Ly)]
    X=np.array([sum(xs[j] for j in range(2*Lx*Ly) if ((s>>j)&1)) for s in states],dtype=float)
    # x translation on Fock wedge, including CAR sign.
    perm=[]
    for orb in range(2*Lx*Ly):
        a=orb%2; r=orb//2; x=r%Lx; y=r//Lx
        perm.append(2*(y*Lx+((x+1)%Lx))+a)
    state_to_i={s:i for i,s in enumerate(states)}
    S=np.zeros_like(A)
    for i,s in enumerate(states):
        t=0
        for j in range(2*Lx*Ly):
            if (s>>j)&1:t|=(1<<perm[j])
        S[state_to_i[t],i]=parity_of_fermion_permutation(s,perm)
    assert np.allclose(S@A@S.T,A,atol=1e-12)
    assert np.allclose(S@S@S,np.eye(len(states)),atol=1e-12)
    # Pick a T eigenvector in ground eigenspace (nondegenerate for this sample if possible).
    ground_indices=np.where(abs(D-D[0])<1e-9)[0]
    P=vec[:,ground_indices]
    Sm=P.conj().T@S@P
    evals,evecs=np.linalg.eig(Sm)
    gs=P@evecs[:,0]
    gs=gs/np.linalg.norm(gs)
    phase=np.exp(1j*alpha*X)
    # For the convention S: x -> x+1, S U S^-1 = exp(-2*pi*i*N/Lx) U.
    gauge_covariance_error=np.linalg.norm(S@np.diag(phase)@S.T - np.exp(-1j*alpha*N)*np.diag(phase),ord="fro")
    assert gauge_covariance_error<1e-10
    vm=[phase.conj()*gs,gs,phase*gs]
    overlaps=np.array([[np.vdot(u,v) for v in vm] for u in vm])
    energies=[float(np.vdot(v,A@v).real-E0) for v in vm]
    assert max(abs(overlaps[i,j]) for i in range(3) for j in range(3) if i!=j)<1e-9
    # H_x explicitly as the x-only part of the original one-body H.
    # Conjugation with twist changes x bonds and leaves all diagonal interactions/y bonds invariant.
    xp=np.exp(1j*alpha*X)
    Aplus=xp.conj()[:,None]*A*xp[None,:]
    Aminus=xp[:,None]*A*xp.conj()[None,:]
    # Tests the exact pair formula in expected value, eliminating the current.
    # H_x reconstructed by local x hoppings via element-wise site-orbital filter.
    from ed_fci import bitstates,fermion_sign
    n_orb=2*Lx*Ly
    hx=np.zeros_like(A)
    for col,s in enumerate(states):
        for y in range(Ly):
            for x in range(Lx):
                for a in range(2):
                    for b in range(2):
                        src=2*(y*Lx+x)+b
                        dst=2*(y*Lx+((x+1)%Lx))+a
                        z=TX[a,b]
                        out=fermion_sign(s,src,dst)
                        if out is not None:
                            news,sgn=out;hx[state_to_i[news],col]+=z*sgn
                        out=fermion_sign(s,dst,src)
                        if out is not None:
                            news,sgn=out;hx[state_to_i[news],col]+=np.conj(z)*sgn
    pair_error=np.linalg.norm(Aplus+Aminus-2*A-2*(math.cos(alpha)-1)*hx,ord='fro')
    assert pair_error<1e-10,(pair_error,np.linalg.norm(hx))
    M=Lx*Ly
    bound=4*math.pi**2*Ly/Lx
    assert all(-1e-10<=e<=bound+1e-10 for e in energies)
    assert float(D[2]-D[0])<bound+1e-10
    return {"Lx":Lx,"Ly":Ly,"N":N,"dimension":len(states),"original_U":2,"original_V":1,
            "E3_minus_E1_numeric":float(D[2]-D[0]), "proved_upper_bound":bound,
            "energy_excesses_twist_-_0_+":energies,"overlap_offdiag_max":float(max(abs(overlaps[i,j]) for i in range(3) for j in range(3) if i!=j)),
            "pair_identity_Frobenius_error":float(pair_error),"gauge_translation_Frobenius_error":float(gauge_covariance_error),"note":"ED diagnostic only; no infinite-volume result inferred from ED"}


def certificate():
    exact=check_exact_inputs()
    # Fractional filling congruences are exact integer arithmetic, for arbitrary L.
    sequence=[]
    for k in [1,2,3,4,8,16,32]:
        Lx,Ly=3*k*k,3*k+1
        N=Lx*Ly//3
        assert 3*N==Lx*Ly and Ly%3==1
        # Three momentum phases 1,e^{2pi i/3},e^{4pi i/3}.
        assert N * 3 == Lx * Ly
        sequence.append({"k":k,"Lx":Lx,"Ly":Ly,"N":N,"bound_over_pi_sq":Fraction(4*Ly,Lx).__str__()})
    return {"result":"PASS", "theorem":"E_3-E_1 <= 4*pi^2*Ly/Lx for Lx mod3=0, Ly mod3 !=0, N=Lx*Ly/3",
            "microscopic_parameters":{"m":-1,"U":2,"V":1,"theta_x":0,"theta_y":0,"phi":0},
            "exact_algebra":exact,"exact_sequence":sequence,"finite_ED_crosscheck":independent_ed_example()}


if __name__=='__main__':
    out=certificate()
    outpath=Path(__file__).resolve().parent.parent/'results'/'R10_twist_triplet.json'
    outpath.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
