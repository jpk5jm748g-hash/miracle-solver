#!/usr/bin/env python3
"""Independent exact finite electronic spectrum Kubo vs free-energy check.

Uses the same T3-Mobius Peierls structure, with Gaussian local-phonon
coupling set to zero ONLY in this analytic electromagnetic benchmark.
R26 interacting phonon calculations are in r26_transverse_3d.py.
"""
from pathlib import Path
import numpy as np, math, json
from scipy.linalg import eigh
from scipy.sparse import kron,eye
from scipy.constants import Boltzmann,elementary_charge
from r23_mobius_3d_cluster import ORBS,IXORB,NO,T,electronic
from r26_transverse_3d import one_body_transverse
ROOT=Path(__file__).resolve().parent.parent
KT=Boltzmann*300/elementary_charge;BETA=1/KT

def derivatives():
    h1=np.zeros((NO,NO),complex);h2=h1.copy()
    for i,(r,ch) in enumerate(ORBS):
        if r[1]!=1:continue
        s=(r[0],0,r[2]);j=IXORB[(s,ch)]
        eta=(-1)**r[0]
        v=-T[1]
        d1=v*(2j*math.pi*eta)
        d2=v*(-(2*math.pi)**2)
        h1[i,j]+=d1;h1[j,i]+=np.conj(d1)
        h2[i,j]+=d2;h2[j,i]+=np.conj(d2)
    I=eye(NO,format='csr')
    return (kron(h1,I)+kron(I,h1)).toarray(),(kron(h2,I)+kron(I,h2)).toarray()

def f(a):
    he0,_=electronic(0.)
    hh=one_body_transverse(a)-one_body_transverse(0.)
    ham=he0+kron(hh,eye(NO,format='csr'))+kron(eye(NO,format='csr'),hh)
    E=np.linalg.eigvalsh(ham.toarray())
    return float(E[0]-KT*np.log(np.exp(-(E-E[0])/KT).sum()))

def run():
    he0,_=electronic(0.)
    E,V=eigh(he0.toarray(),check_finite=False)
    p=np.exp(-(E-E[0])/KT);p/=sum(p)
    H1,H2=derivatives()
    cur=V.conj().T@H1@V
    aa=V.conj().T@H2@V
    dia=float(np.sum(p*np.real(aa.diagonal())))
    jmean=float(np.sum(p*np.real(cur.diagonal())))
    dif=E[None,:]-E[:,None]
    w=np.empty_like(dif)
    mask=(abs(dif)<1e-9)
    denom=dif.copy();denom[mask]=1.
    w[:]=(p[:,None]-p[None,:])/denom
    w[mask]=(BETA*(p[:,None]+p[None,:])/2)[mask]
    fluct=float((w*abs(cur)**2).sum().real-BETA*jmean**2)
    kubo=dia-fluct
    f0=f(0.)
    rows=[]
    for h in (.01,.005,.0025,.00125):
        sec=(f(h)+f(-h)-2*f0)/h**2
        rows.append({'a':h,'central_secant_eV':sec,'deviation_from_Kubo_eV':sec-kubo})
    out={'T_K':300,'electronic_matrix_dim':len(E),'Gaussian_phonon':'zero-coupling Ward/Kubo control only',
         'diamagnetic_curvature_eV':dia,'paramagnetic_connected_integral_eV':fluct,
         'current_mean_eV':jmean,'exact_Lehmann_Kubo_curvature_eV':kubo,'finite_difference_rows':rows,
         'scope':'Independent exact noninteracting-phonon control verifies Kubo normalization and finite-difference convergence; it does not certify the interacting M=1/M=2 transverse curvature or a Meissner effect.'}
    (ROOT/'results/r26_kubo_check.json').write_text(json.dumps(out,indent=2))
    assert abs(rows[-1]['deviation_from_Kubo_eV'])<.001
    print(json.dumps(out,indent=2))
if __name__=='__main__':run()
