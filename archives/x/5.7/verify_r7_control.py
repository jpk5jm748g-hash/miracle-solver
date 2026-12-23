#!/usr/bin/env python3
"""Constrained field functional: finite-ring numerical witness, not global optimum."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
import verify_r5_control as RC
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path('results'); N=40; dt=.5; target=RC.TARGET
m=RC.matrices(); Hc=m['Hc']; Hs=m['Hs']; Hu=m['Hu']; D=m['D']; ground=m['ground']
def eval_states(x,sub=8):
    nodes=np.r_[0,x,0]; h=dt/sub
    j=np.repeat(np.arange(N),sub); k=np.tile(np.arange(sub),N)
    s=[]; HH=[]; HD=[]
    for c in (RC.C1,RC.C2):
        z=(k+c)/sub; a=z*z*(3-2*z); s.append(a)
        v=nodes[j]*(1-a)+nodes[j+1]*a
        HH.append(Hu+np.cos(v)[:,None,None]*Hc+np.sin(v)[:,None,None]*Hs)
        HD.append(-np.sin(v)[:,None,None]*Hc+np.cos(v)[:,None,None]*Hs)
    mat=[]; der0=[];der1=[]
    for a,b in ((RC.A2,RC.A1),(RC.A1,RC.A2)):
        mat.append(a*HH[0]+b*HH[1]);der0.append(a*(1-s[0])[:,None,None]*HD[0]+b*(1-s[1])[:,None,None]*HD[1]);der1.append(a*s[0][:,None,None]*HD[0]+b*s[1][:,None,None]*HD[1])
    def inter(a):return np.stack(a,axis=1).reshape(-1,6,6)
    E,V=np.linalg.eigh(inter(mat)); Vh=V.conj().transpose(0,2,1)
    U=(V*np.exp(-1j*h*E)[:,None,:])@Vh
    kernel=-1j*h*np.exp(-.5j*h*(E[:,:,None]+E[:,None,:]))*np.sinc(h*(E[:,:,None]-E[:,None,:])/(2*np.pi))
    ds=[V@(kernel*(Vh@inter(a)@V))@Vh for a in (der0,der1)]
    states=[ground]
    for u in U:states.append(u@states[-1])
    p=states[-1]; O=np.stack([D,Hc]); adj=(O@p).T.copy(); grads=np.zeros((2,N+1)); jj=np.repeat(j,2)
    for i in range(len(U)-1,-1,-1):
        for l in (0,1):grads[:,jj[i]+l]+=2*(adj.conj().T@(ds[l][i]@states[i])).real
        adj=U[i].conj().T@adj
    return np.array([np.vdot(p,D@p).real,np.vdot(p,Hc@p).real+4]),grads[:,1:-1]
def field(x):
    y=np.r_[0,x,0]; df=np.diff(y);return 1.2/dt*np.dot(df,df),1.2/dt*2*(2*y[1:-1]-y[:-2]-y[2:])
def optimize(x,sub,it):
    cache=[None,None]
    def get(x):
        if cache[0] is None or not np.array_equal(x,cache[0]):cache[:]=[x.copy(),eval_states(x,sub)]
        return cache[1]
    cons=[{'type':'eq','fun':lambda x:get(x)[0][0]-target,'jac':lambda x:get(x)[1][0]}, {'type':'ineq','fun':lambda x:.019-get(x)[0][1],'jac':lambda x:-get(x)[1][1]}]
    r=minimize(field,x,jac=True,method='SLSQP',bounds=[(-np.pi,np.pi)]*(N-1),constraints=cons,options={'maxiter':it,'ftol':1e-9}); val=get(r.x)[0]
    log=dict(sub=sub,success=bool(r.success),iterations=int(r.nit),message=str(r.message),field=float(r.fun),D=float(val[0]),kinetic_excess=float(val[1]));print(log,flush=True);return r.x,log

def main():
    old=np.loadtxt(OUT/'r5_control_nodes.csv',delimiter=',',skiprows=1)[:,2]; v=old[1:-1]; F0=field(v)[0]; logs=[]
    rng=np.random.default_rng(77); dx=rng.normal(size=len(v));dx/=np.linalg.norm(dx); a,b=eval_states(v); eps=1e-5; fd=(eval_states(v+eps*dx)[0]-eval_states(v-eps*dx)[0])/(2*eps); assert np.max(abs(fd-b@dx))<1e-6
    best=v
    for x in (.3*np.sin(np.pi*np.arange(1,N)/N)**2*np.cos(6.112484015*np.arange(1,N)*dt),):
        z,l=optimize(x,6,160);logs.append(l)
        if abs(l['D']-target)<5e-4 and l['kinetic_excess']<.024 and field(z)[0]<field(best)[0]:best=z
    z,l=optimize(best,20,100);logs.append(l)
    if abs(l['D']-target)<5e-4 and l['kinetic_excess']<.024:best=z
    nodes=np.r_[0,best,0]; np.savetxt(OUT/'r7_control_nodes.csv',np.c_[np.arange(N+1),np.arange(N+1)*dt,nodes],delimiter=',',header='node,time,peierls_phase',comments='',fmt=['%d','%.17g','%.17g'])
    info,rec=RC.continuous_ode(best,m); F=field(best)[0]; B=float(np.linalg.norm(Hc,2)+np.linalg.norm(Hs,2)); Wmin=info['fundamental_exact_energy_cost_at_target_D']; lower=Wmin**2/(N*dt*B**2)
    info.update(field_squared=F,old_field_squared=F0,reduction_factor=F0/F,field_lower_bound=lower,kinetic_ceiling=.025,optimization=logs,gradient_check=float(np.max(abs(fd-b@dx))))
    print('ODE witness',json.dumps(info),flush=True)
    assert abs(info['D_target_mismatch'])<.001 and info['kinetic_excess']<.025 and abs(info['work_ledger_residual'])<1e-7 and F<F0
    (OUT/'r7_control.json').write_text(json.dumps(info,indent=2)+'\n'); arr=np.asarray(rec);np.savetxt(OUT/'r7_control_dynamics.csv',arr,delimiter=',',header='t,A,electric_field,D,S_pi,energy,work,kinetic_energy,partial_A_energy',comments='')
    fig,ax=plt.subplots(2,1,figsize=(7.7,5.8),sharex=True);ax[0].plot(arr[:,0],arr[:,2],label='R7 reduced-field'); tt=np.linspace(0,20,641);ax[0].plot(tt,[-RC.waveform(t,old)[1] for t in tt],alpha=.5,label='R5 internal optimum');ax[0].set_ylabel('Dimensionless field');ax[0].legend();ax[1].plot(arr[:,0],arr[:,3]);ax[1].axhline(target,ls='--',color='black',label='Target');ax[1].set(xlabel='Time (hbar/t_h)',ylabel='Doublon/site');ax[1].legend();fig.tight_layout();fig.savefig(OUT/'figure17_field_constrained.png',dpi=170);plt.close(fig);print(json.dumps(info,indent=2),flush=True);print('R7 FIELD PASS',flush=True)
if __name__=='__main__':main()
