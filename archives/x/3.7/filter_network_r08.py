"""Linear classical circuit validation of the R08 three-mode filter targets.
Each port is a separate surrogate; no transmon nonlinear levels, chip/package EM or common feedline.
All capacitance/inductance targets are synthetic; no process claims.
"""
from pathlib import Path
import numpy as np,json,math
from scipy.optimize import root
P=Path(__file__).resolve().parent
r=json.loads((P/'results_r08.json').read_text());Cq=77.4809172986365 # fF total diagonal
# scaled frequencies GHz, times ns; use physical SI matrices then eigenvalues /1e9.
def circuit(fq,fr,pars,Cqr,Cport):
    # parameters: normalized bare freq q,r,f (GHz), rf mutual cap fF
    q,r,f,Cm=pars
    Cdiag=np.array([Cq,500.,500.]);ground=Cdiag-np.array([Cqr,Cqr+Cm,Cm+Cport]);assert min(ground)>0
    C=np.zeros((4,4)); C[:3,:3]=np.diag(ground)
    for a,b,cv in [(0,1,Cqr),(1,2,Cm),(2,3,Cport)]:
        C[a,a]+=cv;C[b,b]+=cv;C[a,b]-=cv;C[b,a]-=cv
    C*=1e-15;G=np.diag([0.,0.,0.,1/50]);A=np.vstack([np.eye(3),np.zeros((1,3))]);Ls=1/((2*math.pi*np.array([q,r,f])*1e9)**2*Cdiag*1e-15)
    K=np.block([[-np.linalg.solve(C,G),-np.linalg.solve(C,A)],[np.diag(1/Ls)@A.T,np.zeros((3,3))]])
    E=np.linalg.eigvals(K)/(2*math.pi*1e9);pos=E[E.imag>0]
    if len(pos)!=3:raise ValueError('Unexpected pole count')
    i=np.argmin(abs(pos.imag-fq));qe=pos[i];other=np.delete(pos,i);iread=np.argmax(other.real);re=other[iread];fe=other[1-iread]
    return qe,re,fe,Ls,ground,C
out=[]
for spec in r['filter']['synthesis']:
    ch=spec['channel'];fq=5.5 if ch=='S' else 5.;fr=spec['fr_GHz'];Cqr=spec['C_qr_fF'];Cport=spec['series_port_C_fF'];cm=spec['C_rf_fF']
    def eq(x):
        qe,re,fe,*_=circuit(fq,fr,x,Cqr,Cport);return [qe.imag-fq,re.imag-fr,fe.imag-fr,-2*re.real-.002]
    sol=root(eq,[fq,fr,fr,cm],tol=1e-10)
    assert sol.success and max(abs(np.array(eq(sol.x))))<1e-8 and sol.x[3]>0
    p=sol.x.copy(); qe,re,fe,Ls,ground,C=circuit(fq,fr,p,Cqr,Cport);T=1e6/(-2*qe.real*2*math.pi*1e9)
    assert np.linalg.eigvalsh(C).min()>0 and all(x.real<0 for x in [qe,re,fe])
    out.append(dict(channel=ch,target_q_GHz=fq,filter_readout_GHz=fr,ground_C_fF=ground.tolist(),L_nH=(Ls*1e9).tolist(),C_qr_fF=Cqr,C_rf_fF=float(p[3]),C_port_fF=Cport,port_R_ohm=50.,qubit_Tpurcell_us=T,readout_linewidth_MHz=float(-2000*re.real),filter_linewidth_MHz=float(-2000*fe.real),root_residual_GHz=float(max(abs(np.array(eq(p)))))))
    if ch=='S':
        from scipy.optimize import brentq
        p0=p.copy()
        def tun(q):
            x=p0.copy();x[0]=q;return circuit(5.,fr,x,Cqr,Cport)[0].imag-5
        p0[0]=brentq(tun,4.9,5.1,xtol=1e-13);qe,re,fe,Ls,_,_=circuit(5.,fr,p0,Cqr,Cport)
        out[-1]['tuned_q_5GHz']=dict(Lq_nH=float(Ls[0]*1e9),Tpurcell_us=float(1e6/(-2*qe.real*2*math.pi*1e9)),readout_linewidth_MHz=float(-2000*re.real))
(P/'filter_network_r08.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));print('PASS passive circuit poles and refit')
