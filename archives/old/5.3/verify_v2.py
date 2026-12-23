"""V2 finite-cylinder radial BdG calculation. Numerical, not interval certified.
Units hbar=a=g=n0=1. Radial inner product integral r dr; angular and axial averages.
"""
import numpy as np
from scipy.sparse import diags,bmat
from scipy.sparse.linalg import spsolve,eigs
from scipy.optimize import brentq
from pathlib import Path
import csv,json
P=Path(__file__).resolve().parent

def radial(R,N):
    h=R/N; r=(np.arange(N)+.5)*h; w=r*h; sw=np.sqrt(w)
    faces=np.arange(1,N)*h
    off=-faces/(h*np.sqrt(w[:-1]*w[1:]))
    main=(np.arange(N)*h+np.arange(1,N+1)*h)/(h*w); main[-1]+=R/(h*w[-1])
    def H(l): return diags([off,main+l*l/r**2,off],[-1,0,1],format='csc')
    b=np.zeros(N); b[-1]=2*R/(h*sw[-1]); x=sw*r/np.sqrt(r*r+2); T=H(1)
    for it in range(30):
        f=x/sw; res=T@x+(f*f-1)*x-b
        if np.linalg.norm(res,np.inf)<2e-10: break
        x-=spsolve(T+diags(3*f*f-1),res)
    f=x/sw; residual=np.linalg.norm(T@x+(f*f-1)*x-b,np.inf); assert residual<1e-7
    B=diags(f*f,format='csc'); D=diags(2*f*f-1,format='csc')
    def mode(m,k,target):
        A=H(1+m)+D+diags(np.full(N,k*k)); C=H(m-1)+D+diags(np.full(N,k*k)); L=bmat([[A,B],[-B,-C]],format='csc')
        vals,vecs=eigs(L,k=6,sigma=target,tol=1e-11,v0=np.linspace(.1,1,2*N))
        candidates=[]
        for lam,v in zip(vals,vecs.T):
            if abs(lam.imag)>1e-8: continue
            v=v.real; s=np.dot(v[:N],v[:N])-np.dot(v[N:],v[N:]);
            if s<=1e-8 or lam.real<=0: continue
            v/=np.sqrt(s); v*=np.sign(v[np.argmax(abs(v))]); candidates.append((lam.real,v,float(np.linalg.norm(L@v-lam.real*v)/np.linalg.norm(v))))
        if not candidates: raise RuntimeError((R,N,m,k,vals))
        lam,v,res=min(candidates,key=lambda a:a[0]); return lam,v[:N]/sw,v[N:]/sw,res
    ac=mode(-2,0,3/R)
    def gap(k): return 2*mode(-1,k,.3/R)[0]-ac[0]
    br=None; prev=None
    for k in np.linspace(.04,.75,50):
        try: y=gap(k)
        except RuntimeError: prev=None; continue
        if prev is not None and y*prev[1]<0: br=(prev[0],k); break
        prev=(k,y)
    if br is None: raise RuntimeError(('no crossing',R,N))
    k=brentq(gap,*br,xtol=2e-12); om,u,v,res=mode(-1,k,.3/R); oa,U,V,resa=ac
    C=2*np.sum(w*f*(U*(u*u+2*u*v)+V*(v*v+2*v*u)))
    return dict(R=R,N=N,h=h,core_res=float(residual),k_res=float(k),axial_period=float(2*np.pi/k),omega_K=float(om),omega_A=float(oa),detuning=float(oa-2*om),overlap_abs=float(abs(C)),eig_res_K=res,eig_res_A=resa)

def nodal_rows():
    rows=[]
    for k in [1,2,4,8,16,32,64,128]:
        e=np.exp(-k); A2=2-e*e; kin=(A2+k*k*e*e)/2; pot=(A2*A2+e**4)/16; h=kin+pot; phase=np.sqrt(2*(4-h))
        rows.append(dict(k=k,length=8*np.pi*k,mass_density=1,energy_before=h,phase=phase,energy_after=h+phase**2/2,jacobian_min=np.sqrt(A2)*k*e))
    return rows

def main():
    bdg=[]
    for R in [20,40,80]:
        for h in [.2,.1,.05]:
            d=radial(R,int(R/h)); bdg.append(d); print(d,flush=True)
    nodal=nodal_rows()
    for name,rows in [('bdg_v2',bdg),('nodal_v2',nodal)]:
        with (P/(name+'.csv')).open('w',newline='') as f:
            wr=csv.DictWriter(f,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
    (P/'results_v2.json').write_text(json.dumps(dict(bdg=bdg,nodal=nodal),indent=2))
if __name__=='__main__':main()
