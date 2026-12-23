"""Isotropic linearized pairing kernel for R006's printed discrete Al spectra.
Coulomb pseudopotential 0.10, symmetric 1000-K cutoff; finite-Matsubara model.
Floating-point eigenvalues are convergence diagnostics, not certified physical Tc.
"""
from pathlib import Path
import json,numpy as np
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parent
KB_RY=0.00008617333262145/13.605693122994

def matrix(modes,T,N,mu=.1,wc_K=1000.):
    modes=[r for r in modes if not r['gamma_excluded']]
    l=np.array([float(F(r['weight'])*F(r['lambda_printed'])) for r in modes]); w2=np.array([float(F(r['w2_Ry2'])) for r in modes])
    n=np.arange(N);j=np.arange(2*N);L=(l[:,None]*w2[:,None]/(w2[:,None]+(2*np.pi*T*KB_RY*j)**2)).sum(axis=0)
    B=(2*n+1)+L[0]+2*np.r_[0,np.cumsum(L[1:N])]
    chi=(np.pi*T*(2*n+1)<=wc_K)
    A=L[np.abs(n[:,None]-n[None,:])]+L[n[:,None]+n[None,:]+1]-2*mu*np.outer(chi,chi)
    K=A/np.sqrt(B[:,None]*B[None,:])
    return K
if __name__=='__main__':
    x=json.loads((ROOT/'r006_material_audit.json').read_text())['Al'];out=[]
    for a in x:
        r=next(r for r in a['rows'] if r['width_Ry']==.02);rows=[]
        for T in [.5,1.,2.,4.,10.]:
            s=[]
            for N in [64,128,256,512]:
                k=matrix(r['modes'],T,N);s.append(dict(N=N,lambda_max=float(np.linalg.eigvalsh(k)[-1])))
            rows.append(dict(T_K=T,resolutions=s));print(a['alat_bohr'],T,s,flush=True)
        out.append(dict(alat_bohr=a['alat_bohr'],mu_star=.1,cutoff_K=1000,rows=rows,source_artifact=a['artifact'],width_Ry=.02,scope='finite discrete spectral model, unvalidated physical and truncation error'))
    (ROOT/'r007_pairing.json').write_text(json.dumps(out,indent=2)+'\n')
