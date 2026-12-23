"""Finite microscopic cycle, resource ledger and buffer regeneration audit.
The 432-dimensional closed dilation uses one hot, cold, memory and phase cell.
External output record storage is not modeled as free.
"""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm
from scipy.special import xlogy
from verify_r07 import calc,kernel,stat,swap,PH,PC,THETA,AUX
from verify_r05 import model

def apply(rho,U,which,dims):
    n=len(dims);rem=[i for i in range(n) if i not in which];order=which+rem;back=np.argsort(order);p=order+[i+n for i in order];b=list(back)+list(back+n);D=int(np.prod([dims[i] for i in which]));R=int(np.prod([dims[i] for i in rem]));t=rho.reshape(dims+dims).transpose(p).reshape(D,R,D,R)
    t=np.einsum('ai,irjs,bj->arbs',U,t,U.conj(),optimize=True)
    return t.reshape([dims[i] for i in order]*2).transpose(b).reshape(rho.shape)

def reduced(rho,which,dims):
    n=len(dims);rem=[i for i in range(n) if i not in which];o=which+rem;D=int(np.prod([dims[i] for i in which]));R=int(np.prod([dims[i] for i in rem]));return np.trace(rho.reshape(dims+dims).transpose(o+[i+n for i in o]).reshape(D,R,D,R),axis1=1,axis2=3)
def entropy(rho):
    z=np.maximum(np.linalg.eigvalsh(rho),0);return float(-sum(xlogy(z,z)))
def energy(rho,h):return float(np.real(np.trace(rho@np.diag(h))))
def main():
    b=calc(1.45156445,2.47189103,.00790856,True);x,y,l,e,E=[b[k] for k in ['x','y','retention','e','gap']];a=np.exp(-y);q=np.array([1-2*e,e,e]);m=model(PH,PC,x,y);P,_,_=kernel(m,e,l,E);p=stat(P)
    # tensor order: S=H,C,M; BH,BC,BM,D. Start product with bath cells.
    dims=[2,2,3,2,2,3,3];qs=[np.array([1-PH,PH]),np.array([1-PC,PC]),q,np.ones(3)/3];v=p.copy()
    for z in qs:v=np.kron(v,z)
    rho0=np.diag(v);rho=rho0.copy().astype(complex);C=np.zeros((6,6))
    for i in range(2):
      for j in range(3):C[3*i+(j+i)%3,3*i+j]=1
    rho=apply(rho,C,[0,2],dims);U=np.eye(4,dtype=complex);U[1,1]=U[2,2]=np.cos(x);U[1,2]=U[2,1]=-1j*np.sin(x);rho=apply(rho,U,[0,1],dims);rho=apply(rho,C.T,[0,2],dims)
    ph=np.exp(2j*np.pi*np.outer(np.arange(3),np.arange(3))/3).ravel();rho=apply(rho,np.diag(ph),[2,6],dims)
    pop_before=1-reduced(rho,[2],dims)[0,0].real
    rho=apply(rho,np.sqrt(l)*np.eye(9)-1j*np.sqrt(1-l)*swap(3),[2,5],dims);pop_after=1-reduced(rho,[2],dims)[0,0].real
    ramp=E*(pop_before-pop_after)
    U2=np.sqrt(a)*np.eye(4)-1j*np.sqrt(1-a)*swap(2)
    rho=apply(rho,U2,[0,3],dims);rho=apply(rho,U2,[1,4],dims)
    sr=reduced(rho,[0,1,2],dims);hs=[[0,2],[0,1],[0,E,E],[0,0,0]];betas=[.25,2.,50.,50.];de=[];ds=[];kl=[]
    for i in range(4):
        r=reduced(rho,[i+3],dims);s0=float(-sum(xlogy(qs[i],qs[i])));delta=entropy(r)-s0;de.append(energy(r,hs[i])-np.dot(qs[i],hs[i]));ds.append(delta);kl.append(betas[i]*de[-1]-delta)
    changeS=entropy(sr)-float(-sum(xlogy(p,p)));totalcorr=changeS+sum(ds);sigma=changeS+np.dot(betas,de);gross=-sum(de);res=dict(trace=float(abs(np.trace(rho)-1)),stationarity=float(np.max(abs(sr-np.diag(p)))),memory_heat=float(abs(de[2]-ramp)),first_law=float(abs(gross-(b['mean_current']-b['memory_heat']))),entropy_identity=float(abs(sigma-totalcorr-sum(kl))))
    # Local exact replacement, reference-correlated input, via matched-H full SWAP.
    rng=np.random.default_rng(501);reseterr=0;speederr=0
    for _ in range(40):
        for dim in [2,3]:
            h=np.r_[0,np.ones(dim-1)];q1=np.exp(-h);q1/=q1.sum();a0=rng.normal(size=(2*dim,2*dim))+1j*rng.normal(size=(2*dim,2*dim));rho1=a0@a0.conj().T;rho1/=np.trace(rho1);rho1a=np.kron(rho1,np.diag(q1));out=apply(rho1a,swap(dim),[1,2],[2,dim,dim]);reseterr=max(reseterr,np.max(abs(reduced(out,[0,1],[2,dim,dim])-np.kron(reduced(rho1,[0],[2,dim]),np.diag(q1)))))
            # random energy-block Hermitian with spectral norm <=1, arbitrary input excited |1>.
            total=h[:,None]+h[None,:];mask=total.ravel()[:,None]==total.ravel()[None,:];A=rng.normal(size=(dim*dim,dim*dim))+1j*rng.normal(size=(dim*dim,dim*dim));A=(A+A.conj().T)*mask;A/=np.linalg.norm(A,2);t=rng.uniform(0,np.pi/2);V=expm(-1j*t*A);rhoin=np.kron(np.diag(np.eye(dim)[1]),np.diag(q1));r=V@rhoin@V.conj().T;g=reduced(r,[0],[dim,dim])[0,0].real;speederr=max(speederr,max(0,g-q1[0]*np.sin(t)**2))
    res['replacement']=float(reseterr);res['speed_bound']=float(speederr);assert max(res.values())<1e-12 and totalcorr>=-1e-12 and min(kl)>=-1e-12,(res,kl)
    data=dict(full_dilation_dimension=int(np.prod(dims)),finite_cycle_bath_energy_changes=de,system_entropy_change=changeS,total_correlation=totalcorr,bath_relative_entropies=kl,entropy_production=float(sigma),mechanical_output_before_aux=gross,net_after_aux=gross-AUX,regeneration_cases=80,speed_bound_cases=80,residuals=res,scope='One full finite-bank cycle initialized at stationary working-system marginal; each successive fresh-carrier cycle repeats this marginal. Full bank restoration without maintained external thermal carriers cannot provide net output.')
    Path(__file__).with_name('results_finite_bank_r07.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
if __name__=='__main__':main()
