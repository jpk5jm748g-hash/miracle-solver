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
OUT=Path('results'); N=80; dt=.25; target=RC.TARGET
m=RC.matrices(); Hc=m['Hc']; Hs=m['Hs']; Hu=m['Hu']; D=m['D']; ground=m['ground']
def eval_states(x,sub=8):
    nodes=np.r_[0,x,0]; h=dt/sub
    j=np.repeat(np.arange(N),sub); k=np.tile(np.arange(sub),N)
    s=[]; HH=[]; HD=[]
    for c in (RC.C1,RC.C2):
        z=(k+c)/sub; a=z; s.append(a)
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
    y=np.r_[0,x,0]; df=np.diff(y);return 1/dt*np.dot(df,df),1/dt*2*(2*y[1:-1]-y[:-2]-y[2:])
def optimize(x,sub,it):
    cache=[None,None]
    def get(x):
        if cache[0] is None or not np.array_equal(x,cache[0]):cache[:]=[x.copy(),eval_states(x,sub)]
        return cache[1]
    cons=[{'type':'eq','fun':lambda x:get(x)[0][0]-target,'jac':lambda x:get(x)[1][0]}, {'type':'ineq','fun':lambda x:.01899-get(x)[0][1],'jac':lambda x:-get(x)[1][1]}]
    r=minimize(field,x,jac=True,method='SLSQP',bounds=[(-np.pi,np.pi)]*(N-1),constraints=cons,options={'maxiter':it,'ftol':1e-9}); val=get(r.x)[0]
    log=dict(sub=sub,success=bool(r.success),iterations=int(r.nit),message=str(r.message),field=float(r.fun),D=float(val[0]),kinetic_excess=float(val[1]));print(log,flush=True);return r.x,log

def main():
    from scipy.integrate import solve_ivp
    old=np.loadtxt(OUT/'r7_control_nodes.csv',delimiter=',',skiprows=1)[:,2]
    best=np.array([RC.waveform(t,old)[0] for t in np.arange(1,N)*dt]); logs=[]
    for sub,it in [(5,120),(12,100)]:
        z,l=optimize(best,sub,it); logs.append(l); best=z
    nodes=np.r_[0,best,0];np.savetxt(OUT/'r8_control_nodes.csv',np.c_[np.arange(N+1),np.arange(N+1)*dt,nodes],delimiter=',',header='node,time,peierls_phase',comments='',fmt=['%d','%.17g','%.17g'])
    y=np.r_[ground,0j]; initial=float(np.vdot(ground,(Hu+Hc)@ground).real)
    for j in range(N):
        v0=nodes[j];slope=(nodes[j+1]-v0)/dt
        def rhs(t,y):
            v=y[:-1];a=v0+slope*t;H=Hu+np.cos(a)*Hc+np.sin(a)*Hs;dH=-np.sin(a)*Hc+np.cos(a)*Hs
            return np.r_[-1j*H@v,slope*np.vdot(v,dH@v).real]
        sol=solve_ivp(rhs,(0,dt),y,rtol=2e-12,atol=2e-14,method='DOP853');assert sol.success;y=sol.y[:,-1]
    v=y[:-1];E=float(np.vdot(v,(Hu+Hc)@v).real); W=float(y[-1].real)
    info=dict(F=field(best)[0],D=float(np.vdot(v,D@v).real),kinetic_excess=float(np.vdot(v,Hc@v).real+4),absorbed_work=W,work_error=E-initial-W,norm_error=float(abs(np.vdot(v,v).real-1)),optimization=logs)
    print(info,flush=True)
    assert abs(info['D']-target)<1e-6 and info['kinetic_excess']<.019 and abs(info['work_error'])<1e-8 and info['F']<2.254827785036007
    (OUT/'r8_control.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps(info,indent=2),flush=True)
if __name__=='__main__':main()
