"""Single-emission geometric ray model: isotropic, uniform source, scalar Fresnel probability.
Every absorption terminates the trial as recycling; escaping means vacuum transmission.
At reflection polarization is not tracked (unpolarized reset approximation).
"""
import json, math
from pathlib import Path
import numpy as np
N=60000; J=300; a=.012; h=.0025; nidx=1.45; q=.999; delta=.01

def simulate(angle,alpha,seed):
    rng=np.random.default_rng(seed);s=math.tan(math.radians(angle)); normals=np.array([[1,s,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]],float);bounds=np.array([a,a,a,a,h,h]);length=np.linalg.norm(normals,axis=1);normals/=length[:,None];bounds/=length
    pos=[];count=0
    while count<N:
        size=int((N-count)*1.15)+10;xyz=rng.uniform([-a,-a,-h],[a*(1+abs(s)),a,h],size=(size,3));xyz=xyz[(xyz@normals.T<=bounds).all(axis=1)];pos.append(xyz);count+=len(xyz)
    X=np.concatenate(pos)[:N];D=rng.normal(size=(N,3));D/=np.linalg.norm(D,axis=1)[:,None];rem=rng.exponential(1/alpha,size=N);esc=0;absorbed=0;maxbounce=0
    for bounce in range(J):
        if not len(X):break
        vn=D@normals.T;den=np.where(vn>1e-14,vn,1);dist=np.where(vn>1e-14,(bounds-X@normals.T)/den,np.inf);face=np.argmin(dist,axis=1);t=dist[np.arange(len(X)),face];assert t.min()>-1e-10
        lost=rem<=t;absorbed+=int(lost.sum());live=~lost;X=X[live];D=D[live];face=face[live];t=t[live];rem=rem[live]-t
        if not len(X):break
        cosi=np.sum(D*normals[face],axis=1);sin2=nidx*nidx*np.maximum(0,1-cosi*cosi);can=sin2<1;cost=np.sqrt(np.maximum(0,1-sin2));Rs=((nidx*cosi-cost)/(nidx*cosi+cost))**2;Rp=((cosi-nidx*cost)/(cosi+nidx*cost))**2;trans=np.where(can,1-(Rs+Rp)/2,0);out=rng.random(len(X))<trans;esc+=int(out.sum());keep=~out;X=X[keep]+t[keep,None]*D[keep];D=D[keep]-2*cosi[keep,None]*normals[face[keep]];rem=rem[keep];maxbounce=bounce+1
    unresolved=len(X);assert esc+absorbed+unresolved==N
    # Familywise Hoeffding bound for all 6 experiments and 2 binary indicators.
    radius=math.sqrt(math.log(12/delta)/(2*N));lo=max(0,esc/N-radius);hi=min(1,(esc+unresolved)/N+radius)
    def ext(e):return q*e/(1-q+q*e)
    return dict(angle_deg=angle,alpha_m_inv=alpha,seed=seed,N=N,esc=esc,reabsorbed=absorbed,unresolved=unresolved,max_bounces=maxbounce,escape_lower_estimate=esc/N,escape_upper_estimate=(esc+unresolved)/N,familywise_99pct_Hoeffding=[lo,hi],eta_external_from_lower_estimate=ext(esc/N),eta_external_99pct=[ext(lo),ext(hi)])
if __name__=='__main__':
 rows=[]
 for angle in [0,5]:
  for alpha in [1,10,50]:
   r=simulate(angle,alpha,20261203+int(angle)*100+alpha);rows.append(r);print(r,flush=True)
 c=math.sqrt(1-1/nidx**2);cap=3*(1-c);assert c>1/math.sqrt(2)
 Path('r05_escape.json').write_text(json.dumps(dict(n=nidx,geometric_rectangular_cap=cap,eta_ext_cap=q*cap/(1-q+q*cap),rays=rows,scope='geometric optics; no measured absorption, polarization evolution or surface roughness'),indent=2)+'\n')
