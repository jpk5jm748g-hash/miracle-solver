#!/usr/bin/env python3
"""Floating-point DIAGNOSTICS ONLY; exact proof is in the two verify_exact scripts."""
import numpy as np
from math import sqrt,pi

def displacement(d,p,q,adjusted=False):
    omega=np.exp(2j*pi/d)
    X=np.roll(np.eye(d,dtype=complex),1,axis=0)
    Z=np.diag(omega**np.arange(d))
    D=np.linalg.matrix_power(X,p)@np.linalg.matrix_power(Z,q)
    if adjusted: D=(-np.exp(1j*pi/d))**(p*q)*D
    return D

def projector(d):
    if d==2:
        s=sqrt(3)
        return np.array([[3+s,s*(1-1j)],[s*(1+1j),3-s]],complex)/6
    if d==3:
        return np.array([[0,0,0],[0,1,-1],[0,-1,1]],complex)/2
    if d==4:
        s=sqrt(5); u=(s-1)/(2*sqrt(2))+1j*sqrt(1+s)/2
        C=[[None,u,-1,1/u],[u,1/u,-1/u,1/u],[-1,-u,-1,1/u],[1/u,u,u,u]]
        P=np.zeros((d,d),complex)
        for p in range(d):
            for q in range(d):
                phase=1 if (p,q)==(0,0) else C[p][q]/sqrt(5)
                D=displacement(d,p,q,True)
                P+=phase*D.conj().T/d
        return P
    raise ValueError('Only exact low-dimensional fiducials d=2,3,4')

def gaussian_eigs(d,t=0.6,M=18):
    K=np.zeros((d,d),dtype=float)
    for j in range(d):
        for k in range(d):
            K[j,k]=sum(np.exp(-t*(j-k+m*d)**2) for m in range(-M,M+1))
    lam=np.linalg.eigvalsh(K)
    return lam[0],lam[-1]

def main():
    print('DIAGNOSTIC ONLY: floats are not accepted as exact SIC certificates.')
    for d in (2,3,4):
        P=projector(d)
        G=np.zeros((d*d,d*d),complex)
        ops=[displacement(d,p,q) for p in range(d) for q in range(d)]
        V=[]
        ew,ev=np.linalg.eigh(P)
        psi=ev[:,-1]
        for D in ops: V.append(D@psi)
        V=np.asarray(V).T
        G=V.conj().T@V
        max_off=max(abs(abs(G[j,k])**2-1/(d+1)) for j in range(d*d) for k in range(d*d) if j!=k)
        twirl=sum((D@P@D.conj().T for D in ops),np.zeros((d,d),complex))
        gauss_min,gauss_max=gaussian_eigs(d)
        spec=np.linalg.eigvalsh(G)
        print(f'd={d}: projector_idempotent_max={np.max(abs(P@P-P)):.3e}; POVM_twirl_max={np.max(abs(twirl-d*np.eye(d))):.3e};')
        print(f'     overlap_err_max={max_off:.3e}; Gram_quad_max={np.max(abs(G@G-d*G)):.3e}; Gram_eigen_min={spec.min():.3e},max={spec.max():.9f}')
        print(f'     periodized_Gaussian_kernel_eigen_min={gauss_min:.9e},max={gauss_max:.9e}; product_kernel_full_rank={gauss_min>0}')
        alpha,beta,gamma=1.4,-0.8,2.2
        W=np.diag(np.exp(-1j*alpha*np.arange(d)/d))
        X0=displacement(d,1,0);Z0=displacement(d,0,1)
        Xalpha=np.roll(np.eye(d,dtype=complex),1,axis=0);Xalpha[0,d-1]=np.exp(1j*alpha)
        Zbeta=np.exp(1j*beta/d)*Z0
        aerr=np.max(abs(Xalpha-np.exp(1j*alpha/d)*W@X0@W.conj().T))
        berr=np.max(abs(Zbeta-np.exp(1j*beta/d)*W@Z0@W.conj().T))
        psi_tw=np.exp(1j*gamma)*W@psi
        Ptw=np.outer(psi_tw,psi_tw.conj())
        eerr=np.max(abs(Ptw-W@P@W.conj().T))
        print(f'     T3_gauge_shift_err={aerr:.3e}; phase_err={berr:.3e}; orbit_projector_err={eerr:.3e}')
    for p in (2,3,5):
        om=np.exp(2j*pi/p)
        F=np.array([[om**(j*k)/sqrt(p) for k in range(p)] for j in range(p)],complex)
        if p==2: Q=np.diag([1,1j])
        else: Q=np.diag([om**(j*(j-1)//2) for j in range(p)])
        uz=Q@F
        errs=[]
        for x in range(p):
            for y in range(p):
                D=displacement(p,x,y)
                Dp=displacement(p,(-y)%p,(x-y)%p)
                act=uz@D@uz.conj().T
                scalar=np.trace(Dp.conj().T@act)/p
                errs.append(np.max(abs(act-scalar*Dp)))
        print(f'Zauner Clifford p={p}: maximum_projective_covariance_error={max(errs):.3e}')
if __name__=='__main__': main()
