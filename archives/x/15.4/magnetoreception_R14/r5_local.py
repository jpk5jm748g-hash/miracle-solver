"""Two spin-1 nuclei, two-way classical switching, local relaxation and unequal rates.
Sparse Liouville solve plus independent time integration, residual and flux checks.
Model parameters declared; no native calibration. Frequencies rad/us, B mT."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
from pathlib import Path
import json
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve,expm_multiply
from scipy.stats import binom,beta
import r3_spin as r3
import r5_quadrupoles as q5
ROOT=Path(__file__).resolve().parent
A=[r3.A[0]];B=[r3.B[0]];dims=[2,3,2,3];d=36;Z=9
S=[np.array([r3.embed(a,i,dims) for a in r3.spin(.5)]) for i in (0,2)]
N=[np.array([r3.embed(a,i,dims) for a in r3.spin(1)]) for i in (1,3)]
P=np.eye(d)/4-sum(S[0][j]@S[1][j] for j in range(3));T=np.eye(d)-P
Id=sp.eye(d,format='csc',dtype=complex)
def vec(a):return a.reshape(-1,order='F')
def mat(a):return a.reshape((d,d),order='F')
def kron(a,b):return sp.kron(a,b,format='csc')
def liou(H,ks,kt,local):
    H=sp.csc_matrix(H);K=sp.csc_matrix(ks*P+kt*T)
    L=-1j*(kron(Id,H)-kron(H.T,Id))-.5*(kron(Id,K)+kron(K.T,Id))
    if local:
        # gamma D[S_z] electron local dephasing and delta sum D[I_i] nuclear isotropic mixing
        for O,rate in [(S[0][2],.4),(S[1][2],.6)]+[(O,.15) for a in N for O in a]:
            O=sp.csc_matrix(O);R=O.getH()@O
            L+=rate*(kron(O.conj(),O)-.5*(kron(Id,R)+kron(R.T,Id)))
    return L

def run(theta,local,switch):
    q5.r4.radical=q5.quadrupole
    b=.05*r3.direction(theta)
    h0,*_=q5.r4.make(A,B,b,1,1.8,0)
    h1,*_=q5.r4.make(A,B,b,1.01,2,5)
    ks=[1.2,.9];kt=[.7,1.1];a,b=(.8,.3) if switch else (0.,0.)
    E=sp.eye(d*d,format='csc',dtype=complex)
    L0=liou(h0,ks[0],kt[0],local);L1=liou(h1,ks[1],kt[1],local)
    L=sp.bmat([[L0-a*E,b*E],[a*E,L1-b*E]],format='csc')
    init=np.r_[vec(P/Z),np.zeros(d*d)]
    x=spsolve(-L,init);res=init+L@x
    R=sum(np.linalg.norm(mat(v),ord='nuc') for v in np.split(res,2));X=[mat(v) for v in np.split(x,2)]
    s=float(sum(k*np.trace(P@v).real for k,v in zip(ks,X)));t=float(sum(k*np.trace(T@v).real for k,v in zip(kt,X)))
    herm=max(np.linalg.norm(v-v.conj().T) for v in X); mineig=min(np.linalg.eigvalsh((v+v.conj().T)/2).min() for v in X)
    assert abs(s+t-1)<1e-10 and mineig>-1e-10 and herm<1e-10 and R<1e-10
    check=None
    if theta==0 and local and switch:
        # augmented evolution integrates sink probabilities without numerical quadrature
        fs=np.r_[ks[0]*vec(P.T),ks[1]*vec(P.T)][None,:]
        ft=np.r_[kt[0]*vec(T.T),kt[1]*vec(T.T)][None,:]
        M=sp.bmat([[L,sp.csc_matrix((2*d*d,2))],[sp.csc_matrix(np.vstack([fs,ft])),sp.csc_matrix((2,2))]],format='csc')
        z=expm_multiply(30*M,np.r_[init,0.,0.]);tail=sum(np.trace(mat(v)).real for v in np.split(z[:-2],2)); diff=float(abs(z[-2]-s))
        assert diff<=np.exp(-.7*30)+1e-9
        check=dict(T_us=30,remaining_trace=float(tail),singlet_difference=diff,analytic_tail=float(np.exp(-.7*30)),ledger=float(abs(z[-2]+z[-1]+tail-1)))
    return dict(theta=theta,local=local,switch=switch,s=s,t=t,residual_trace_norm=float(R),hermiticity=float(herm),min_eigenvalue=float(mineig),check=check)

def main():
    records=[]
    for local in (False,True):
        for switch in (False,True):
            for theta in (0,90,180):
                v=run(theta,local,switch);records.append(v);print(v,flush=True)
    data=np.genfromtxt(ROOT/'r4_RF_map_pairs.csv',delimiter=',',names=True,dtype=None,encoding='utf8');z=np.sort(data['with_RF']-data['without_RF']);n=len(z);k=max(k for k in range(1,n//2+1) if 1-2*binom.cdf(k-1,n,.5)>=.95)
    ci=[float(z[k-1]),float(z[n-k])];coverage=float(1-2*binom.cdf(k-1,n,.5))
    import pandas as pd
    subj=pd.read_csv(ROOT/'r4_map_pairs.csv').groupby('id').difference.mean(); pos=int((subj>0).sum()); nn=len(subj)
    out=dict(records=records,contrasts=[dict(local=records[i]['local'],switch=records[i]['switch'],transverse_minus_parallel=records[i+1]['s']-records[i]['s'],reverse_minus_parallel=records[i+2]['s']-records[i]['s']) for i in range(0,len(records),3)],behavior=dict(n=n,median=float(np.median(z)),order_index=k,median_CI=ci,coverage=coverage,minimum_symmetric_margin_for_this_interval=max(map(abs,ci)),positive_learning_fraction_CI=[float(beta.ppf(.025,pos,nn-pos+1)),float(beta.ppf(.975,pos+1,nn-pos))]))
    (ROOT/'r5_local.json').write_text(json.dumps(out,indent=2)+'\n');print(out['contrasts'],out['behavior'],flush=True)
if __name__=='__main__':main()
