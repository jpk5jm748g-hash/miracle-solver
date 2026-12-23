#!/usr/bin/env python3
"""Half-filled spinless two-orbital 2x2x2 torus with orbital exchange seam and all eight local oscillators.
This is a separate model from the spinful R6 cube. Total boson number <=1, common vacuum initial state.
"""
import json, math
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.integrate import solve_ivp
import verify_r2 as R2
from verify_r7_transport import cutoff
OUT=Path('results'); shape=(2,2,2); coords=list(np.ndindex(*shape)); idx={p:i for i,p in enumerate(coords)}; n=8; U=8.; g=.01; Om=1.; T=2.; A=.5; omega=8.; tau=.4
states=R2.bits(16,8); states=list(states); index={b:j for j,b in enumerate(states)}; d=len(states)
links=[]
for i,p in enumerate(coords):
    for ax in range(3):
        q=list(p);q[ax]=(q[ax]+1)%2;j=idx[tuple(q)];swap=int(ax==0 and p[0]==1)
        for orb in range(2):links.append((ax,2*i+orb,2*j+(orb^swap)))

def hopping(chi=None):
    chi=np.zeros(8) if chi is None else chi; K=[]
    for ax in range(3):
        r=[];c=[];v=[]; ls=[(a,b) for k,a,b in links if k==ax]
        for i,st in enumerate(states):
            for a,b in ls:
                mv=R2.move(st,b,a)
                if mv is not None:
                    dest,sign=mv;r.append(index[dest]);c.append(i);v.append(sign*np.exp(1j*(np.pi/4+chi[b//2]-chi[a//2])))
        K.append(sp.coo_matrix((v,(r,c)),shape=(d,d)).tocsr())
    return K

def main():
    K=hopping();Hc=-(K[0]+K[0].getH());Hs=-1j*(K[0]-K[0].getH());Tper=sum((-(k+k.getH()) for k in K[1:]),sp.csr_matrix((d,d),dtype=complex));
    X=np.array([[((s>>(2*i))&1)+((s>>(2*i+1))&1)-1 for i in range(8)] for s in states],dtype=float);D=np.sum(X*X,axis=1)/(2*n);Hu=sp.diags(U*n*D,format='csr');base=Tper+Hu;H0=base+Hc
    # independent gauge reassembly with phase differences, normalized by matrix norm
    chi=np.linspace(-.3,.4,8);Kg=hopping(chi);phase=np.exp(1j*((X+1)@chi));G=sp.diags(phase,format='csr');gauge=max(float(sp.linalg.norm(kg-G@k@G.getH())) for kg,k in zip(Kg,K));assert gauge<1e-10
    e,V=eigsh(H0,k=1,which='SA',tol=1e-11,v0=np.random.default_rng(7).normal(size=d));p0=np.zeros((d,9),complex);p0[:,0]=V[:,0];gres=np.linalg.norm(H0@V[:,0]-e[0]*V[:,0]);print('electronic dimension',d,'gauge',gauge,'initial residual',gres,flush=True)
    def phasefun(t,amp):
        z=t-T/2;env=np.exp(-z*z/(2*tau*tau));s=np.sin(np.pi*t/T);ss=s*s;c=np.cos(omega*z);da=(2*s*np.cos(np.pi*t/T)*np.pi/T-z/tau**2*ss)*c-omega*ss*np.sin(omega*z)
        return amp*env*ss*c,amp*env*da
    def components(p,a):
        Tmat=np.cos(a)*(Hc@p)+np.sin(a)*(Hs@p)+Tper@p;Um=Hu@p;P=np.zeros_like(p);P[:,1:]=Om*p[:,1:];ep=np.empty_like(p);ep[:,0]=g*np.sum(X*p[:,1:],axis=1);ep[:,1:]=g*X*p[:,0,None];return Tmat,Um,P,ep
    def exp(p,q):return float(np.vdot(p,q).real)
    def run(amp):
        def rhs(t,y):
            p=y[:-1].reshape(d,9);a,ad=phasefun(t,amp);c=Hc@p;s=Hs@p;z=base@p+np.cos(a)*c+np.sin(a)*s;z[:,1:]+=Om*p[:,1:]+g*X*p[:,0,None];z[:,0]+=g*np.sum(X*p[:,1:],axis=1)
            W=ad*exp(p,-np.sin(a)*c+np.cos(a)*s);return np.r_[-1j*z.ravel(),complex(W)]
        sol=solve_ivp(rhs,(0,T),np.r_[p0.ravel(),0j],method='DOP853',rtol=3e-9,atol=3e-11,max_step=.04);assert sol.success
        pf=sol.y[:-1,-1].reshape(d,9);Ei=np.array([exp(p0,v) for v in components(p0,0)]);Ef=np.array([exp(pf,v) for v in components(pf,0)]);W=sol.y[-1,-1].real;delta=Ef-Ei
        res=dict(amplitude=amp,D_initial=float(D@np.sum(abs(p0)**2,axis=1)),D_final=float(D@np.sum(abs(pf)**2,axis=1)),delta_energy_components=delta.tolist(),absorbed_work=float(W),ledger_error=float(delta.sum()-W),norm_error=float(abs(np.linalg.norm(pf)**2-1)),phonon_population=float(np.sum(abs(pf[:,1:])**2)),steps=len(sol.t));assert abs(res['ledger_error'])<1e-6 and res['norm_error']<1e-7; print(res,flush=True);return res
    p=run(A);q=run(0.);a=math.sqrt(8)*g*T;bound=cutoff(a,2);r=dict(electronic_dimension=d,boson_dimension=9,dimension=d*9,local_modes=8,total_boson_cutoff=1,U=U,g=g,Omega=Om,T=T,omega=omega,tau=tau,orbital_exchange_x_seam=True,gauge_residual=gauge,initial_electronic_eigensolver_residual=float(gres),initial_state='electronic ground candidate tensor all-mode vacuum; finite g present from t=0',pump=p,no_pump=q,full_vs_exact_truncated_state_bound=bound,D_difference_truncated=p['D_final']-q['D_final'],D_difference_cutoff_error_bound=2*(a**3/3)+a**4/2,full_projected_state_error_bound=a**3/3,full_tail_probability_bound=a**4/2,D_single_cutoff_error_bound=a**3/3+a**4/4,all_assertions_passed=True)
    (OUT/'r7_multimode.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2));print('R7 MULTIMODE PASS')
if __name__=='__main__':main()
