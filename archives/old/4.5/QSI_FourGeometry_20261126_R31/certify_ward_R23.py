#!/usr/bin/env python3
"""QSI-23 exact microscopic XXZ longitudinal Ward/f-sum certificates.

Checks the OPERATOR identity and THERMAL spectral moment via independent
matrix constructions. The universal theorem is algebraic; finite tests are
regression diagnostics rather than a substitute for proof.
"""
import json
from pathlib import Path
import numpy as np

I2=np.eye(2,dtype=complex)
Z=np.diag([0.5,-0.5]).astype(complex)
PLUS=np.array([[0,1],[0,0]],complex)
MINUS=PLUS.conj().T

def at(n,index,op):
    k=np.array([[1.]],complex)
    for t in range(n):k=np.kron(k,op if t==index else I2)
    return k

def check(n,seed,beta=0.93):
    rng=np.random.default_rng(seed)
    zz=[at(n,i,Z) for i in range(n)]
    up=[at(n,i,PLUS) for i in range(n)]
    down=[at(n,i,MINUS) for i in range(n)]
    # sparse random weighted exchange graph on n spin sites
    bonds=[(i,(i+1)%n) for i in range(n)] + ([(0,2),(1,3)] if n>=4 else [])
    bonds=list(dict.fromkeys(tuple(sorted(b)) for b in bonds))
    if n==2:bonds=[(0,1)]
    diagonal=rng.normal(size=2**n)
    Hd=np.diag(diagonal.astype(complex))
    H=Hd.copy()
    f=rng.normal(size=n)+1j*rng.normal(size=n)
    A=sum((f[i]*zz[i] for i in range(n)),np.zeros_like(H))
    K_sum=np.zeros_like(H)
    term_list=[]
    for i,j in bonds:
        J=rng.normal()+1j*rng.normal()
        T=up[i]@down[j]
        K=J*T+np.conj(J)*T.conj().T
        H-=K
        K_sum+=abs(f[i]-f[j])**2*K
        term_list.append({'i':i,'j':j,'Jabs':abs(J),'fdiff2':abs(f[i]-f[j])**2})
    comm=lambda X,Y:X@Y-Y@X
    nested=comm(A.conj().T,comm(H,A))
    err=float(np.linalg.norm(nested-K_sum))
    assert err < 1e-10,(n,seed,err)
    evals,U=np.linalg.eigh(H)
    boltz=np.exp(-beta*(evals-evals[0]));p=boltz/sum(boltz)
    rho=(U*p)@U.conj().T
    C=float(np.real(np.trace(rho@K_sum)/(2*n)))
    assert C>=-1e-12
    CA=U.conj().T@A@U
    thermal=0.0
    # independent positive-frequency fluctuation-dissipation moment
    for m in range(len(evals)):
        for l in range(m):
            de=evals[m]-evals[l]
            if de<=1e-11:continue
            wab=(p[l]*(abs(CA[m,l])**2+abs(CA[l,m])**2)/(2*n))
            thermal += de*(1-np.exp(-beta*de))*wab
    assert abs(C-thermal)<1e-10,(C,thermal)
    simple_upper=sum(b['Jabs']*b['fdiff2'] for b in term_list)/(2*n)
    assert C<=simple_upper+1e-10
    return {'n_spins':n,'seed':seed,'operator_residual':err,'spectral_residual':abs(C-thermal),
            'weighted_f_sum':C,'upper_bound':simple_upper,'number_of_bonds':len(bonds)}

def check_dimer():
    # Exact two-spin spectral weight with no fitted parameters.
    J=1.7
    T=at(2,0,PLUS)@at(2,1,MINUS)
    H=-J*(T+T.conj().T)
    ground=np.array([0,1,1,0],complex)/np.sqrt(2)
    excited=np.array([0,1,-1,0],complex)/np.sqrt(2)
    assert abs(np.vdot(ground,H@ground)+J)<1e-12
    assert abs(np.vdot(excited,H@excited)-J)<1e-12
    for theta in (0,np.pi/3,np.pi/2,np.pi):
        A=at(2,0,Z)+np.exp(1j*theta)*at(2,1,Z)
        m0=abs(np.vdot(excited,A@ground))**2/2
        m1=(2*J)*m0
        assert abs(m0-0.5*np.sin(theta/2)**2)<1e-12
        assert abs(m1-J*np.sin(theta/2)**2)<1e-12
    return {'J':J,'momenta_checked':[0,'pi/3','pi/2','pi'],
            'exact_spectral_gap':2*J, 'status':'PASS'}

def main():
    rows=[check(n,seed) for n in (2,4,6) for seed in (0,1,2)]
    # Check exact spin U(1) symmetry for common uniform f, in separate inputs
    for n in (2,4,6):
        rng=np.random.default_rng(n)
        J=[rng.normal()+1j*rng.normal() for _ in range(n)]
        S=sum(at(n,i,Z) for i in range(n))
        for i in range(n):
            j=(i+1)%n
            if i==j:continue
            T=at(n,i,PLUS)@at(n,j,MINUS)
            K=J[i]*T+J[i].conjugate()*T.conj().T
            assert np.linalg.norm(S@K-K@S)<1e-10
    obj={'version':'QSI-23','scope':'microscopic XXZ, arbitrary diagonal Hd and complex Hermitian XY bond amplitudes',
         'algebraic_identity':'[A_f^dag,[H,A_f]]=sum_(ij)|f_i-f_j|^2 (J_ij S_i^+ S_j^-+c.c.)',
         'thermal_f_sum':'0.5 integral_0inf dE E(1-exp(-beta E))(S_f(E)+S_fdag(E)) = <nested>/(2 Ns)',
         'status':'PASS','checks':rows,'dimer':check_dimer()}
    out=Path(__file__).resolve().parent/'data'/'ward_R23_certificate.json'
    out.write_text(json.dumps(obj,indent=2)+'\n')
    print('PASS QSI-23 operator and finite-temperature spectral identities,',len(rows),'matrices')
    print('max operator residual',max(x['operator_residual'] for x in rows))
    print('PASS exactly solvable two-spin dimer calibration')
    print('max spectral residual',max(x['spectral_residual'] for x in rows))
if __name__=='__main__': main()
