#!/usr/bin/env python3
"""Reduced fixed-axis H2 radial/electronic parity model, actual inherited V2 pulse.
Not continuum/rotation/ionization certification. Common fixed ECG frame.
"""
from ecg import *
from strongfield import pulse_params
from scipy.interpolate import CubicSpline
from scipy.fft import dst,idst
from scipy.sparse import diags,kron,eye,block_diag
from scipy.sparse.linalg import eigsh
from time import monotonic
AUFS=.024188843265857
p=np.loadtxt(D/'ecg_basis.csv',delimiter=',',skiprows=1)
s0,_,_=raw(p,p,R0,-1,pairwise=True); po=p[s0>1e-10]
ee,ce,_=ritz(p,R0);eo,co,_=ritz(po,R0,-1)
_,_,Z=raw(p,po,R0,-1)
Tfs,field=pulse_params()
Rs=np.linspace(.7,3.5,71)
def mat(p,coef,parity,k):
    A,b=params(p,R0); C=A[None,:]; d=b[None,:]; A=A[:,None]; b=b[:,None]; coef=coef[:,:k]; out=[]
    for R in Rs:
        h=0.
        for swap in (False,True):
            c=C[...,::-1,::-1] if swap else C; v=d[...,::-1] if swap else d
            for sign in (1,-1): h=h+(1 if sign==1 else parity)*prim(A,b,c,sign*v,R)[1]/4
        H=coef.T@h@coef; out.append((H+H.T)/2)
    return np.array(out)
def run(N,k,dtfs):
    t0=monotonic(); x=np.linspace(Rs[0],Rs[-1],N+2)[1:-1]; dx=x[1]-x[0]; mu=1836.15267343/2
    K=1/(2*mu*dx**2); kin=diags([-K*np.ones(N-1),2*K*np.ones(N),-K*np.ones(N-1)],[-1,0,1]);
    Ve=CubicSpline(Rs,mat(p,ce,1,k),axis=0)(x);Vo=CubicSpline(Rs,mat(po,co,-1,k),axis=0)(x)
    He=kron(kin,eye(k),format='csc')+block_diag(list(Ve),format='csc'); E,gv=eigsh(He,k=2,which='SA',tol=1e-10); order=np.argsort(E);E=E[order];gv=gv[:,order].reshape(N,k,2)
    psi=np.zeros((N,2*k),complex);psi[:,:k]=gv[:,:,0];target=gv[:,:,1]
    V=np.zeros((N,2*k,2*k));V[:,:k,:k]=Ve;V[:,k:,k:]=Vo;ev,U=np.linalg.eigh(V)
    Dm=np.zeros((2*k,2*k));dip=ce[:,:k].T@Z@co[:,:k];Dm[:k,k:]=dip;Dm[k:,:k]=dip.T;dv,Q=la.eigh(Dm)
    steps=int(np.ceil(Tfs/dtfs));dt=Tfs/steps/AUFS; kphase=np.exp(-.5j*dt*4*K*np.sin(np.pi*np.arange(1,N+1)/(2*(N+1)))**2)[:,None]; vphase=np.exp(-.5j*dt*(ev-E[0]));Ut=U.transpose(0,2,1)
    def kstep(a):return idst(dst(a,type=1,axis=0,norm='ortho')*kphase,type=1,axis=0,norm='ortho')
    def vstep(a):return (U@(vphase*(Ut@a[...,None])[...,0])[...,None])[...,0]
    maxodd=0.;maxedge=0.
    for j in range(steps):
        Fv=field((j+.5)*Tfs/steps);psi=kstep(psi);psi=vstep(psi);psi=((psi@Q)*np.exp(-1j*dt*Fv*dv))@Q.T;psi=vstep(psi);psi=kstep(psi)
        if j%100==0 or j==steps-1:
            maxodd=max(maxodd,float(np.sum(abs(psi[:,k:])**2)));maxedge=max(maxedge,float(np.sum(abs(psi[[0,-1],:])**2)))
    o=dict(N=N,channels=2*k,steps=steps,Tfs=Tfs,dtfs=Tfs/steps,initial_Eh=float(E[0]),gap_eV=float((E[1]-E[0])*EH),target_probability=float(abs(np.vdot(target,psi[:,:k]))**2),ground_probability=float(abs(np.vdot(gv[:,:,0],psi[:,:k]))**2),odd_final=float(np.sum(abs(psi[:,k:])**2)),max_sampled_odd=maxodd,max_sampled_edge=maxedge,norm_error=float(abs(np.vdot(psi,psi)-1)),elapsed_s=monotonic()-t0)
    print(json.dumps(o),flush=True);return o
if __name__=='__main__':
    rows=[]
    for N,k,dt in [(100,6,.04),(100,6,.02),(140,10,.02)]:
        rows.append(run(N,k,dt));(D/'v6_coupled_pulse.json').write_text(json.dumps(rows,indent=2))
