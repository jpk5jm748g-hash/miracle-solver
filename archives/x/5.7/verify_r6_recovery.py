#!/usr/bin/env python3
"""R6 symmetry-preserving detailed-balance recovery of the R5 pumped ring.
Specified weak-coupling bath, not a fitted material relaxation time."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh,expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import verify_r5_control as RC

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,default=Path('results'));out=ap.parse_args().out
    m=RC.matrices();E,V=eigh(m['Hu']+m['Hc']);p=np.array(json.loads((out/'r6_verification.json').read_text())['thermal']['p']);beta=1.;gamma=.12;wc=12.
    # Two Hermitian bond-coupling operators; both preserve the audited sector.
    S=sum(abs(V.conj().T@A@V)**2 for A in (m['Hc'],m['Hs']))
    q=np.exp(-beta*(E-E.min()));q/=q.sum();K=np.zeros((len(E),len(E)))
    for i in range(len(E)):
        for j in range(i+1,len(E)):
            d=E[j]-E[i];K[i,j]=gamma*S[i,j]*d*np.exp(-d/wc)/(-np.expm1(-beta*d));K[j,i]=np.exp(-beta*d)*K[i,j]
    K-=np.diag(K.sum(axis=0));Q=np.sqrt(q);A=(K*Q[None,:])/Q[:,None];assert np.max(abs(A-A.T))<1e-10
    es,W=eigh(A);gap=-es[-2];assert gap>0 and abs(es[-1])<1e-10 and np.max(abs(K@q))<1e-10
    D=np.diag(V.conj().T@m['D']@V).real;spin=np.diag(V.conj().T@m['S']@V).real
    times=np.linspace(0,12/gap,401);p0=p.copy();Ep=p@E;bound0=np.linalg.norm((p-q)/Q);rr=[]
    for t in times:
        pp=Q*(W@(np.exp(es*t)*(W.T@(p0/Q))));assert min(pp)>-1e-10
        dist=np.sum(abs(pp-q))/2;bound=.5*bound0*np.exp(-gap*t);assert dist<=bound+1e-9
        rel=np.sum(pp[pp>0]*np.log(pp[pp>0]/q[pp>0]));ee=pp@E;rr.append([t,ee,Ep-ee,pp@D,pp@spin,dist,bound,rel])
    a=np.array(rr);np.savetxt(out/'r6_recovery.csv',a,delimiter=',',header='t,energy,bath_heat,D,spin,trace_distance,bound,relative_entropy',comments='');assert np.max(np.diff(a[:,-1]))<1e-10
    fig,ax=plt.subplots(1,2,figsize=(8,3.6));ax[0].plot(a[:,0],a[:,1],label='Electronic energy');ax[0].plot(a[:,0],a[:,2],label='Heat to bath');ax[0].set(xlabel='Time (hbar/t_h)',ylabel='Energy (t_h)');ax[1].semilogy(a[:,0],np.maximum(a[:,5],1e-16),label='Trace distance');ax[1].semilogy(a[:,0],a[:,6],'--',label='Proven spectral-gap bound');ax[1].set(xlabel='Time (hbar/t_h)',ylabel='Distance / bound');
    for x in ax:x.legend(fontsize=7);x.grid(alpha=.2)
    fig.tight_layout();fig.savefig(out/'figure16_recovery_gap.png',dpi=180);plt.close(fig)
    r={'beta':beta,'gamma':gamma,'cutoff':wc,'spectral_gap':float(gap),'time_end':float(times[-1]),'D_initial':float(p@D),'D_gibbs':float(q@D),'D_final':float(a[-1,3]),'S_initial':float(p@spin),'S_final':float(a[-1,4]),'S_gibbs':float(q@spin),'heat_to_bath':float(a[-1,2]),'final_trace_distance':float(a[-1,5]),'distance_bound':float(a[-1,6]),'max_detailed_balance_residual':float(np.max(abs(K*q[None,:]-K.T*q[:,None]))),'all_assertions_passed':True};(out/'r6_recovery.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
if __name__=='__main__':main()
