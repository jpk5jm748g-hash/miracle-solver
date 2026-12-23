#!/usr/bin/env python3
"""Finite split-Fock vs independent Ising HS for doped repulsive p!=q, M=2;
plus positive-minor Hessian and finite differences. Seed 20261121.
"""
import itertools,json,pathlib,sys,math
import numpy as np
from scipy.linalg import expm
from scipy.special import logsumexp
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent))
from verify_static_down_20261121 import dgamma,masks,ep
ROOT=pathlib.Path(__file__).resolve().parent.parent

def make_kin(n,angle,shift):
    K=np.diag([.13,-.16,.06][:n]).astype(complex)+shift*np.eye(n)
    for x in range(n):
        y=(x+1)%n
        t=-.52*np.exp(1j*angle/n)
        if x==n-1:t*=-1
        K[y,x]+=t;K[x,y]+=np.conj(t)
    return K

def fq_trace(Ku,Kd,U,beta,p,q,M):
    N=len(U);Hu,us=dgamma(Ku,p);Hd,ds=dgamma(Kd,q)
    nu,nd=len(us),len(ds)
    kin=np.kron(np.eye(nd),Hu)+np.kron(Hd,np.eye(nu))
    potential=[]
    for d in ds:
      dd=np.array([((d>>j)&1)-.5 for j in range(N)])
      for u in us:
        uu=np.array([((u>>j)&1)-.5 for j in range(N)])
        potential.append(float(np.dot(U,uu*dd)))
    V=np.array(potential)
    E=expm(-beta*kin/M)
    B=E@np.diag(np.exp(-beta*V/M))
    z=float(np.trace(np.linalg.matrix_power(B,M)).real)
    return z

def finite_hs(Ku,Kd,U,beta,p,q):
    N=len(U);M=2;tau=beta/M;gamma=np.arccosh(np.exp(tau*U/2))
    Eu=expm(-tau*Ku);Ed=expm(-tau*Kd)
    allweight=[];min_factor=float('inf');max_res=0
    for signs in itertools.product((-1,1),repeat=N*M):
        ss=np.array(signs).reshape(M,N)
        BU=np.eye(N,dtype=complex);BD=np.eye(N,dtype=complex)
        for row in ss:
            BU=(Eu@np.diag(np.exp(gamma*row)))@BU
            BD=(Ed@np.diag(np.exp(-gamma*row)))@BD
        eu=ep(np.linalg.eigvals(BU),p)
        ed=ep(np.linalg.eigvals(BD),q)
        min_factor=min(min_factor,eu.real,ed.real)
        max_res=max(max_res,abs(eu.imag),abs(ed.imag))
        allweight.append(float((eu*ed).real))
    tot=float(np.exp(-beta*sum(U)/4)*np.mean(allweight))
    return tot,min_factor,max_res

def entropy_stats(K,p,U,beta,phi,sgn):
    N=len(U); tau=beta/2;E=expm(-tau*K);lam=np.sqrt(tau*U)
    inds=list(itertools.combinations(range(N),p))
    feat=[];logw=[]
    for S in inds:
      for T in inds:
        sub=E[np.ix_(S,T)]
        det=abs(np.linalg.det(sub))**2
        if det<1e-280:continue
        vec=np.zeros(2*N)
        vec[list(S)]=sgn*lam[list(S)]
        vec[N+np.array(T)]=sgn*lam[list(T)]
        feat.append(vec)
        logw.append(math.log(det)+vec@phi)
    feat=np.array(feat);logw=np.array(logw)
    prob=np.exp(logw-logsumexp(logw));avg=prob@feat
    cov=(feat-avg).T@(prob[:,None]*(feat-avg))
    return avg,cov

def logdens(Ku,Kd,U,beta,p,q,phi):
    N=len(U);lam=np.sqrt(beta*U/2);Eu=expm(-beta*Ku/2);Ed=expm(-beta*Kd/2)
    Bup=np.eye(N,dtype=complex);Bdn=np.eye(N,dtype=complex)
    for j in range(2):
        Bup=(Eu@np.diag(np.exp(lam*phi[j*N:(j+1)*N])))@Bup
        Bdn=(Ed@np.diag(np.exp(-lam*phi[j*N:(j+1)*N])))@Bdn
    eu=ep(np.linalg.eigvals(Bup),p);ed=ep(np.linalg.eigvals(Bdn),q)
    assert eu.real>0 and ed.real>0 and abs(eu.imag)<1e-9 and abs(ed.imag)<1e-9
    return .5*np.dot(phi,phi)-math.log(eu.real)-math.log(ed.real)

def main():
    beta=.74;Ku=make_kin(3,.38,.06);Kd=make_kin(3,-.51,-.03);U=np.array([.24,.39,.51]);p,q=1,2
    z=fq_trace(Ku,Kd,U,beta,p,q,2)
    hs,mn,mim=finite_hs(Ku,Kd,U,beta,p,q)
    assert abs(z-hs)/z<2e-13
    rng=np.random.default_rng(20261121)
    curv=[]; max_error=0;max_imag=0
    for it in range(25):
        phi=rng.normal(size=6)*1.2
        au,Cu=entropy_stats(Ku,p,U,beta,phi,1)
        ad,Cd=entropy_stats(Kd,q,U,beta,phi,-1)
        hess=np.eye(6)-Cu-Cd
        ev=np.linalg.eigvalsh(hess)
        curv.append([float(ev[0]),float(ev[-1])])
        if it==0:
            eps=2e-4; hnum=np.zeros((6,6))
            for j in range(6):
                for k in range(6):
                    ej=np.zeros(6);ej[j]=eps
                    ek=np.zeros(6);ek[k]=eps
                    hnum[j,k]=(logdens(Ku,Kd,U,beta,p,q,phi+ej+ek)-logdens(Ku,Kd,U,beta,p,q,phi+ej-ek)-logdens(Ku,Kd,U,beta,p,q,phi-ej+ek)+logdens(Ku,Kd,U,beta,p,q,phi-ej-ek))/(4*eps**2)
            max_error=float(np.max(abs(hnum-hess)))
    bound=1-beta*max(U)
    assert min(t[0] for t in curv)>=bound-1e-12
    assert max(t[1] for t in curv)<=1+1e-12
    assert max_error<1e-6
    out=dict(beta=beta,M=2,p=p,q=q,U=U.tolist(),K_up_flux=.38,K_down_flux=-.51,
      split_Fock_trace=z,independent_Ising_HS_sum=hs,relative_error=abs(z-hs)/z,
      minimum_HS_single_spin_factor=mn,max_imaginary_residual=mim,
      uniform_proved_Hessian_interval=[bound,1],observed_Hessian_interval=[min(t[0] for t in curv),max(t[1] for t in curv)],
      finite_difference_Hessian_max_error=max_error,number_hessian_fields=len(curv))
    path=ROOT/'results'/'verify_doped_two_slice_20261121.json';path.write_text(json.dumps(out,indent=2))
    print('Fock',z,'Ising HS',hs,'relative',out['relative_error'])
    print('Hessian bound',bound,1,'observed',out['observed_Hessian_interval'],'Hessian FD',max_error)
    print('Results at',path)

if __name__=='__main__':main()
