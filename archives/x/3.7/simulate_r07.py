"""Reduced circuit dynamics: GHz, ns, energies in h*GHz. All parameters are design assumptions."""
import numpy as np, json, csv, time
from scipy.integrate import solve_ivp
from scipy.optimize import minimize, minimize_scalar
from scipy.linalg import eigh
from design_r07 import *
ROOT=Path(__file__).resolve().parent
Tp=40.; Tr=20.
def entropy(r):
    w=np.clip(np.linalg.eigvalsh((r+r.conj().T)/2),1e-300,1); return -float(w@np.log(w))
def gibbs(H):
    e,v=eigh(H);p=np.exp(-(e-e[0])/TEMP_GHZ);return (v*(p/p.sum()))@v.conj().T
def pulse(t,T,a,drag):
    x=2*np.pi*t/T; f=(1-np.cos(x))/2; df=np.pi/T*np.sin(x);ddf=2*(np.pi/T)**2*np.cos(x)
    return a/(2*T)*(f+1j*drag*df),a/(2*T)*(df+1j*drag*ddf)
def prep_opt():
    d=4;a=np.diag(np.diag(N1,1)[:d-1]/N1[0,1],1);ini=np.eye(d,dtype=complex)[:,:2]
    def cost(x):
        amp,det,drag=x; H=np.diag(E1[:d]-(FS+det*.001)*np.arange(d));
        def fun(t,y):
            c,_=pulse(t,Tp,amp,drag);return (-2j*np.pi*(H+c*a+c.conjugate()*a.T)@y.reshape(d,2)).ravel()
        y=solve_ivp(fun,(0,Tp),ini.ravel(),rtol=2e-8,atol=2e-10,method='DOP853').y[:,-1].reshape(d,2)
        return 1-(abs(y[1,0])**2+abs(y[0,1])**2)/2
    r=minimize(cost,[1.,0.,.5],method='Nelder-Mead',options={'maxiter':140,'xatol':3e-5,'fatol':1e-10, 'initial_simplex':[[1,0,.5],[1.03,0,.5],[1,1,.5],[1,0,-.5]]})
    return r.x,float(r.fun),bool(r.success),int(r.nfev)
class Pair:
    def __init__(self,d=4,T1=100000,Tphi=150000,detMHz=0,gscale=1,rtol=2e-8):
        self.d=d;self.m=d*d;self.T1=T1;self.Tphi=Tphi;self.det=detMHz*.001;self.gscale=gscale;self.rtol=rtol;self.phi=phi
        i=np.eye(d);n=np.arange(d);N=np.diag(n);a=np.diag(np.diag(N1,1)[:d-1]/N1[0,1],1); self.N=np.kron(N,i)+np.kron(i,N);self.A=np.kron(a,i); self.EB=E0[:d]; self.NB=np.diag(N0,1)[:d-1];self.n=n
        self.X=[];self.js=[]
        for side in [0,1]:
            for j in range(1,d):
                l=np.zeros((d,d));l[j-1,j]=1;J=np.kron(l,i) if side==0 else np.kron(i,l);self.js.append((J,J.T,J.T@J,J@J.T))
        for j in range(d-1):
            l=np.zeros((d,d));l[j,j+1]=1;J=np.kron(l,np.diag(self.NB,1).T);self.X.append(J+J.T)
        self.X=np.array(self.X);n1=np.repeat(n,d);n2=np.tile(n,d);self.nd=self.N.diagonal();self.deph=-((n1[:,None]-n1[None,:])**2+(n2[:,None]-n2[None,:])**2)/Tphi
    def matrices(self,t,kind,dur,ctrl):
        if kind=='down':p=self.phi*(1-np.cos(np.pi*t/dur))/2;pd=self.phi*np.pi/(2*dur)*np.sin(np.pi*t/dur)
        elif kind=='up':p=self.phi*(1+np.cos(np.pi*t/dur))/2;pd=-self.phi*np.pi/(2*dur)*np.sin(np.pi*t/dur)
        elif kind=='exchange':p=self.phi;pd=0.
        else:p=0.;pd=0.
        es=ES(p)[:self.d]+self.det*self.n;ns=NS(p)[:self.d-1];de=ES(p,1)[:self.d]*pd;dn=NS(p,1)[:self.d-1]*pd
        hp=np.diag((es[:,None]+self.EB[None,:]).ravel())+Kc*self.gscale*np.tensordot(ns,self.X,axes=1);dh=np.diag(np.repeat(de,self.d))+Kc*self.gscale*np.tensordot(dn,self.X,axes=1)
        if kind in ('prep','extract'):
            amp,det,drag=ctrl;c,dc=pulse(t,dur,amp,drag);det=(FS-F0 if kind=='prep' else 0)+det*.001;phase=np.exp(2j*np.pi*det*t);c0=c*phase;dc0=(dc+2j*np.pi*det*c)*phase
            a=self.A if kind=='prep' else np.kron(np.eye(self.d),np.diag(self.NB/self.NB[0],1));hp=hp+c0*a+c0.conjugate()*a.T;dh=dh+dc0*a+dc0.conjugate()*a.T
        hr=hp-F0*self.N;dh=dh-2j*np.pi*F0*(self.nd[:,None]-self.nd[None,:])*hp
        return hr,hp,dh,es,ns
    def dissipator(self,r,es,ns):
        z=self.deph*r
        for side,(en,nn) in enumerate(((es,ns),(self.EB,self.NB))):
            for n in range(1,self.d):
                rate=(nn[n-1]/nn[0])**2/self.T1;f=np.exp(-(en[n]-en[n-1])/TEMP_GHZ);down=rate/(1+f);up=rate*f/(1+f);j,jt,p,q=self.js[side*(self.d-1)+n-1]
                z+=down*(j@r@jt-.5*(p@r+r@p))+up*(jt@r@j-.5*(q@r+r@q))
        return z
    def stage(self,r,kind,dur,ctrl,sample=0):
        m=self.m;h0=self.matrices(0,kind,dur,ctrl)[1];hf=self.matrices(dur,kind,dur,ctrl)[1]
        def fun(t,y):
            r=y[:m*m].reshape(m,m);hr,hp,dh,es,ns=self.matrices(t,kind,dur,ctrl);z=self.dissipator(r,es,ns);dr=-2j*np.pi*(hr@r-r@hr)+z
            return np.r_[dr.ravel(),np.trace(z@hp).real,np.trace(r@dh).real]
        if kind=='idle':
            from scipy.linalg import expm
            hr,hp,dh,es,ns=self.matrices(0,kind,dur,ctrl); L=np.empty((m*m,m*m),complex)
            for j in range(m*m):
                basis=np.zeros((m,m),complex);basis.flat[j]=1;L[:,j]=(-2j*np.pi*(hr@basis-basis@hr)+self.dissipator(basis,es,ns)).ravel()
            RF=(expm(dur*L)@r.ravel()).reshape(m,m);du=np.trace(hp@(RF-r)).real;info={'stage':kind,'ns':dur,'Q_GHz':float(du),'W_on_GHz':0.,'dU_GHz':float(du),'ledger_residual_GHz':0.,'trace_error':float(abs(np.trace(RF)-1)),'min_eig':float(np.linalg.eigvalsh((RF+RF.conj().T)/2)[0]),'nfev':0}
            if sample:info['trajectory']=[self.observe((expm(t*L)@r.ravel()).reshape(m,m),t,kind,dur,ctrl) for t in np.linspace(0,dur,min(sample+1,6))]
            return RF,info
        sol=solve_ivp(fun,(0,dur),np.r_[r.ravel(),0j,0j],t_eval=np.linspace(0,dur,sample+1) if sample else None,method='DOP853',rtol=self.rtol,atol=self.rtol*.01)
        assert sol.success;rf=sol.y[:m*m,-1].reshape(m,m);Q,W=sol.y[-2:,-1].real;du=np.trace(hf@rf-h0@r).real
        info={'stage':kind,'ns':dur,'Q_GHz':float(Q),'W_on_GHz':float(W),'dU_GHz':float(du),'ledger_residual_GHz':float(du-Q-W),'trace_error':float(abs(np.trace(rf)-1)),'min_eig':float(np.linalg.eigvalsh((rf+rf.conj().T)/2)[0]),'nfev':sol.nfev}
        if sample:info['trajectory']=[self.observe(sol.y[:m*m,j].reshape(m,m),t,kind,dur,ctrl) for j,t in enumerate(sol.t)]
        return rf,info
    def observe(self,r,t=0,kind='idle',dur=1,ctrl=(1,0,0)):
        hr,hp,dh,es,ns=self.matrices(t,kind,dur,ctrl);x=r.reshape(self.d,self.d,self.d,self.d);s=np.trace(x,axis1=1,axis2=3);b=np.trace(x,axis1=0,axis2=2);eqs=gibbs(np.diag(es));eqb=gibbs(np.diag(self.EB));ss=entropy(s);sb=entropy(b);sj=entropy(r)
        Fs=float(np.trace((s-eqs)@np.diag(es)).real-TEMP_GHZ*(ss-entropy(eqs)));Fb=float(np.trace((b-eqb)@np.diag(self.EB)).real-TEMP_GHZ*(sb-entropy(eqb)));eq=gibbs(hp);Fj=float(np.trace((r-eq)@hp).real-TEMP_GHZ*(sj-entropy(eq)))
        return {'t_ns':float(t),'pS0':float(s[0,0].real),'pS1':float(s[1,1].real),'pB0':float(b[0,0].real),'pB1':float(b[1,1].real),'leakS':float(np.trace(s[2:,2:]).real),'leakB':float(np.trace(b[2:,2:]).real),'F_S_GHz':Fs,'F_B_GHz':Fb,'F_joint_GHz':Fj,'I_SB':ss+sb-sj,'S_joint':sj,'energy_GHz':float(np.trace(r@hp).real)}
    def initial(self):return gibbs(self.matrices(0,'idle',1,(1,0,0))[1]).astype(complex)
    def full(self,ctrl,dwell,hold=0,sample=0,extract=False):
        r=self.initial();init=self.observe(r);stages=[];states=[]
        for kind,t in [('prep',Tp),('down',Tr),('exchange',dwell),('up',Tr)]+([('idle',hold)] if hold else []):
            r,inf=self.stage(r,kind,t,ctrl,sample);stages.append(inf);states.append(self.observe(r,t,kind,t,ctrl))
        if extract:
            # Same pulse family, battery carrier and DRAG scaled by its anharmonicity.
            cext=(ctrl[0],ctrl[1]*(E1[2]-2*E1[1])/(E0[2]-2*E0[1]),ctrl[2]*(E1[2]-2*E1[1])/(E0[2]-2*E0[1]));r,inf=self.stage(r,'extract',Tp,cext,sample);stages.append(inf);states.append(self.observe(r,Tp,'extract',Tp,cext))
        pre=states[0];end=states[3];Wprep=stages[0]['W_on_GHz'];Wctl=sum(x['W_on_GHz'] for x in stages[1:4]);Bgain=end['F_B_GHz']-pre['F_B_GHz'];eta=Bgain/(pre['F_joint_GHz']+max(0,Wctl));reset_Q=init['energy_GHz']-states[-1]['energy_GHz'];reset_sigma=init['S_joint']-states[-1]['S_joint']-reset_Q/TEMP_GHZ
        return {'initial':init,'stages':stages,'states':states,'Wprep_GHz':Wprep,'Wcontrol_signed_GHz':Wctl,'battery_exergy_gain_GHz':Bgain,'eta_transfer':eta,'eta_preparation_to_storage':end['F_B_GHz']/sum(max(0,x['W_on_GHz']) for x in stages[:4]),'reset_Q_GHz':reset_Q,'reset_entropy_production':reset_sigma,'cycle_W_on_GHz':sum(x['W_on_GHz'] for x in stages),'cycle_Q_GHz':sum(x['Q_GHz'] for x in stages)+reset_Q,'cycle_ledger_GHz':sum(x['W_on_GHz']+x['Q_GHz'] for x in stages)+reset_Q}
def main():
    tick=time.time();c,cost,ok,n=prep_opt();print('prep',c,cost,ok,n,flush=True)
    p=Pair(3,rtol=1e-7);r,_=p.stage(p.initial(),'prep',Tp,c);r,_=p.stage(r,'down',Tr,c)
    def obj(t):
        q,_=p.stage(r,'exchange',float(t),c);q,_=p.stage(q,'up',Tr,c);return -p.observe(q)['F_B_GHz']
    opt=minimize_scalar(obj,bounds=(25,60),method='bounded',options={'xatol':.03});dwell=float(opt.x);print('dwell',dwell,'objective',opt.fun,flush=True)
    baseline=Pair(4).full(c,dwell,hold=1000,sample=20);print('base',baseline['eta_transfer'],baseline['eta_preparation_to_storage'],baseline['Wcontrol_signed_GHz'],flush=True)
    convergence=[]
    for d,tol in [(2,2e-8),(3,2e-8),(5,2e-8),(4,2e-10)]:
        o=Pair(d,rtol=tol).full(c,dwell);convergence.append({'d':d,'rtol':tol,'eta_transfer':o['eta_transfer'],'eta_prep':o['eta_preparation_to_storage'],'leak':o['states'][3]['leakS']+o['states'][3]['leakB'],'max_residual':max(abs(z['ledger_residual_GHz']) for z in o['stages'])});print('convergence',convergence[-1],flush=True)
    sweep=[]
    for det,g,t1 in [(d,1,100000) for d in [-5,-2,-1,0,1,2,5]]+[(0,g,100000) for g in [.9,.95,1.05,1.1]]+[(0,1,t1) for t1 in [10000,30000,300000]]+[(d,g,50000) for d in [-1,1] for g in [.98,1.02]]:
        o=Pair(3,T1=t1,Tphi=1.5*t1,detMHz=det,gscale=g,rtol=1e-7).full(c,dwell);e=o['states'][3];sweep.append({'det_MHz':det,'gscale':g,'T1_ns':t1,'eta_transfer':o['eta_transfer'],'eta_prep':o['eta_preparation_to_storage'],'leak':e['leakS']+e['leakB'],'pB1':e['pB1'],'Wcontrol_GHz':o['Wcontrol_signed_GHz'],'max_residual':max(abs(z['ledger_residual_GHz']) for z in o['stages'])});print('sweep',sweep[-1],flush=True)
    out={'model':'projected multilevel RWA; phenomenological local thermal Lindblad','pulse':{'duration_ns':Tp,'amplitude_scale':float(c[0]),'carrier_offset_MHz':float(c[1]),'drag_ns':float(c[2]),'isolated_preparation_infidelity':cost,'optimizer_success':ok,'evaluations':n},'ramp_ns':Tr,'dwell_ns':dwell,'dwell_optimizer_success':bool(opt.success),'baseline':baseline,'convergence':convergence,'sweep':sweep,'runtime_seconds':time.time()-tick}
    (ROOT/'simulation_r07.json').write_text(json.dumps(out,indent=2)+'\n');
    with (ROOT/'sweep_r07.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=sweep[0]);w.writeheader();w.writerows(sweep)
if __name__=='__main__':main()
