"""Exact projected two-node active circuit synthesis; direct full static projected test.
No fabricated circuit, no on/off coupler or EM extraction claimed.
"""
import verify_r23 as v
from verify_r23 import np,la,opt,CAL,ROOT
import scipy.constants as co, json
EC,EJ=CAL['EC_MHz'],CAL['EJ_MHz']

def operators(d):
    E,V,n=v.charge(EC,EJ,cut=36,lev=d);E=E-E[0];sz=len(V);shift=np.diag(np.ones(sz-1),1);c=V.T@((shift+shift.T)/2)@V;s=V.T@((shift-shift.T)/(2j))@V
    I=np.eye(d);n1=np.kron(n,I);n2=np.kron(I,n);C=np.kron(c,I)+np.kron(I,c);G=np.kron(c,c)+np.kron(s,s);K=n1@n2;num=np.add.outer(np.arange(d),np.arange(d)).ravel();base=np.add.outer(E,E).ravel();rot=base-CAL['f01_MHz']*num
    return base,rot,num,K,C,G

def construct(d,p,rwa):
    kc,el,es,tau=p;ba,rot,num,K,C,G=operators(d);V=kc*K+el*G+es*C;V-=V[0,0]*np.eye(d*d)
    return np.diag(rot if rwa else ba)+(V*(num[:,None]==num[None,:]) if rwa else V),num

def fit(m):
    d=3
    # exact block in chosen charge basis; calibrate phases via real off-diagonal sign
    a=np.eye(d*d)[:,[d,1]];b=np.stack([np.eye(d*d)[:,d+1],(np.eye(d*d)[:,2*d]+np.eye(d*d)[:,2])/np.sqrt(2)],axis=1)
    tau0=(2*m-1)/500.;ratio=CAL['adjacent_charge_ratios'][1];zpf4=2*EC/EJ;el0=(m+np.sqrt(m*m-ratio**2/2)-m+1)/(2*tau0*zpf4) # initial scale only
    def residual(p):
        H,_=construct(d,p,True);A=a.T@H@a;B=b.T@H@b;phase=2*np.pi*p[-1];
        return np.array([phase*A[0,1].real-np.pi/2,phase*A[0,0].real+np.pi/2,phase*np.trace(B).real+2*np.pi*m,phase*np.sqrt(((B[0,0]-B[1,1]).real/2)**2+abs(B[0,1])**2)-m*np.pi])
    # try multiple starts; unconstrained root then independently reject nonphysical values
    cand=[]
    for el in [500,1500,2500,4000,-1000]:
        for kc in [100,300,-100]:
            r=opt.root(residual,[kc,el,el*.5,tau0],tol=1e-10)
            if np.linalg.norm(residual(r.x))<1e-7 and r.x[-1]>0 and not any(la.norm(r.x-q)<1e-4 for q in cand):cand.append(r.x)
    out=[]
    for p in cand:
        kc,el,es,tau=p;inv=2*co.h*EC*1e6/co.e**2*np.array([[1,kc/(8*EC)],[kc/(8*EC),1]])
        cap=la.inv(inv)*1e15;stability=EJ-es-2*el;phys=bool(0<=kc<8*EC and el>0 and stability>0);rr=dict(m=m,Kcap_MHz=kc,El_MHz=el,Es_MHz=es,tau_ns=tau*1000,Cself_fF=cap[0,0],Cmutual_fF=-cap[0,1],Cground_fF=cap[0,0]+cap[0,1],stability_MHz=stability,pass_static_constraints=phys,residual=float(la.norm(residual(p))),checks=[])
        for d in [3,4,6,8]:
            ids=[0,1,d,d+1];P=np.eye(d*d)[:,ids];target=P[:,[0,2,1,3]]
            R,num=construct(d,p,True);F,num=construct(d,p,False);U=la.expm(-2j*np.pi*tau*R);Uf=np.exp(2j*np.pi*CAL['f01_MHz']*tau*num)[:,None]*la.expm(-2j*np.pi*tau*F)
            # global phase is immaterial; optimize its Frobenius phase, then report spectral norm.
            def measure(U):
                V=U@P;ov=np.trace(target.conj().T@V);err=la.norm(V-np.exp(1j*np.angle(ov))*target,2);leak=la.norm(V-P@(P.T@V),2)**2
                return dict(opnorm_phase_adjusted=float(err),worst_leakage=float(leak),entanglement_overlap=float(abs(ov/4)**2))
            rr['checks'].append(dict(levels=d,RWA=measure(U),full_projected=measure(Uf)))
        out.append(rr)
    return out
if __name__=='__main__':
    out=[]
    for m in [2,3,4,6]:out+=fit(m)
    print(json.dumps(out,indent=2));(ROOT/'results/r24_circuit.json').write_text(json.dumps(out,indent=2))
