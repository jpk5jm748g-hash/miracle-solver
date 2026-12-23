#!/usr/bin/env python3
"""R23 finite 3D two-channel Möbius-seam Holstein-Hubbard cluster.
Full electron-phonon coupling, no vacuum projection; boson TOTAL OCCUPATION <= M
is a transparent Galerkin truncation, not a convergence certificate.
Canonical N_up=N_down=1; this is NOT a fixed-density thermodynamic limit.
"""
import json,itertools,time,math,argparse
from pathlib import Path
import numpy as np
from scipy.sparse import kron,csr_matrix,diags,eye
from scipy.sparse.linalg import eigsh
from scipy.sparse import coo_matrix
from scipy.constants import Boltzmann, elementary_charge
BASE=Path(__file__).resolve().parent.parent
OMEGA=.3;G=.32;SIGMA=.15;T=(.504,.324,.288);U0=.07;U1=.016
CELLS=[(x,y,z) for x in range(2) for y in range(2) for z in range(2)]
IXCELL={r:i for i,r in enumerate(CELLS)}
ORBS=[(r,a) for r in CELLS for a in (0,1)]
IXORB={r:i for i,r in enumerate(ORBS)}
NC=len(CELLS);NO=len(ORBS);NE=NO*NO

def gaussian():
    W=np.zeros((NC,NC))
    for i,r in enumerate(CELLS):
        for j,s in enumerate(CELLS):
            dist2=sum(min(abs(r[k]-s[k]),2-abs(r[k]-s[k]))**2 for k in range(3))
            W[i,j]=math.exp(-dist2/(2*SIGMA**2))
    W/=W.sum(axis=1,keepdims=True)
    assert np.max(abs(W.sum(axis=0)-1))<1e-13
    return W
W=gaussian()

def one_body(flux):
    h=np.zeros((NO,NO),dtype=complex)
    for idx,(r,a) in enumerate(ORBS):
        for ax in range(3):
            s=list(r);s[ax]=(s[ax]+1)%2;s=tuple(s)
            crossing=(ax==0 and r[0]==1)
            bb=1-a if crossing else a
            jj=IXORB[(s,bb)]
            v=-T[ax]*np.exp(2j*np.pi*flux) if crossing else -T[ax]
            h[idx,jj]+=v;h[jj,idx]+=v.conjugate()
    assert np.linalg.norm(h-h.conj().T)<1e-13
    return h

def electronic(flux):
    h=one_body(flux)
    he=kron(csr_matrix(h),eye(NO,format='csr'),format='csr')+kron(eye(NO,format='csr'),csr_matrix(h),format='csr')
    cc=[];rho=np.empty((NE,NC))
    for i,(r,a) in enumerate(ORBS):
        ir=IXCELL[r]
        for j,(s,b) in enumerate(ORBS):
            js=IXCELL[s]
            d=math.sqrt(sum(min(abs(r[k]-s[k]),2-abs(r[k]-s[k]))**2 for k in range(3)))
            cc.append(U1*math.exp(-d)+U0*(i==j))
            rho[NO*i+j,:]=W[ir,:]+W[js,:]
    he+=diags(cc,format='csr')
    return he,rho

def phonons(max_total):
    states=[z for z in itertools.product(range(max_total+1),repeat=NC) if sum(z)<=max_total]
    states.sort(key=lambda x:(sum(x),x))
    ib={v:i for i,v in enumerate(states)}
    B=len(states)
    Ns=np.array([sum(v) for v in states],dtype=float)
    ops=[]
    for i in range(NC):
      row=[];col=[];data=[]
      for j,v in enumerate(states):
        if sum(v)>=max_total:continue
        vv=list(v);vv[i]+=1;pos=ib[tuple(vv)]
        row.append(pos);col.append(j);data.append(math.sqrt(vv[i]))
        row.append(j);col.append(pos);data.append(math.sqrt(vv[i]))
      q=coo_matrix((data,(row,col)),shape=(B,B)).tocsr()
      ops.append(q)
    return B,Ns,ops

def system(flux,max_total):
    he,rho=electronic(flux)
    nb,Ns,ops=phonons(max_total)
    iph=eye(nb,format='csr')
    H=kron(he,iph,format='csr')+kron(eye(NE,format='csr'),diags(OMEGA*Ns,format='csr'),format='csr')
    for i in range(NC):
        H+=G*kron(diags(rho[:,i],format='csr'),ops[i],format='csr')
    return H,Ns

def run(M,flux=0.,k=1):
    tic=time.monotonic();H,Ns=system(flux,M)
    vals,vec=eigsh(H,k=k,which='SA',tol=1e-10,maxiter=10000)
    pos=np.argmin(vals);psi=vec[:,pos].reshape(NO,NO,len(Ns))
    z=np.array([psi[i,i,:] for i in range(NO)])
    P=z.conj()@z.T
    pair=np.linalg.eigvalsh(P)
    assert pair.min()>-1e-10
    weights=np.sum(abs(psi)**2,axis=(0,1))
    mean_n=float(np.dot(weights,Ns))
    last=float(np.dot(weights,(Ns==M).astype(float)))
    return {'boson_total_Nmax':M,'flux_h_over_e':flux,'dim':H.shape[0],
            'ground_energy_eV':float(vals[pos]),'pair_trace':float(np.trace(P).real),'pair_lambda_max':float(pair[-1].real),
            'pair_lambda_max_per_orbital':float(pair[-1].real/NO),'mean_phonon_number':mean_n,
            'probability_total_boson_at_cutoff':last,'wall_s':time.monotonic()-tic}

def gauge():
    z=np.array([(-1)**a for (_,a) in ORBS]);U=np.diag(z)
    ph=.137
    h1=one_body(ph);h2=one_body(ph+.5)
    residual=np.max(np.abs(h2-U@h1@U))
    hnorm=np.max(np.abs(h1-h1.conj().T))
    return {'max_one_body_half_flux_unitary_residual_eV':float(residual),
            'one_body_hermiticity_residual_eV':float(hnorm),'tested_flux':ph}

def main():
    p=argparse.ArgumentParser();p.add_argument('--max',type=int,default=4);args=p.parse_args()
    rows=[]
    for M in range(1,args.max+1):
      z=run(M);rows.append(z);print(z,flush=True)
    z=gauge();print('GAUGE',z,flush=True)
    out={'parameters':{'T_K':300,'g_eV':G,'omega_eV':OMEGA,'gaussian_sigma':SIGMA,'bare_hopping':T,
                       'U0':U0,'U1':U1,'cells':[2,2,2],'channels':2,'spins':2,
                       'electron_sector':'1 up and 1 down (fixed two electrons)','Gaussian_W_normalized_exact':W.tolist()},
         'boson_total_cutoff_variation':rows,'half_flux_gauge_check':z,
         'scope':'Exactly diagonalized 3D two-channel full electron-local-phonon Hamiltonian within a total-boson Galerkin cutoff. No vacuum projection. Values are ground-state (0 K), not 300K finite-density or true infinite Fock results.'}
    (BASE/'results/r23_3d_unprojected_cluster.json').write_text(json.dumps(out,indent=2))

if __name__=='__main__':main()
