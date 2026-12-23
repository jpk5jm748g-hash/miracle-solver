"""Finite opposite-spin Pauli Coulomb collision graph with exact integer momentum/energy.
Screened direct matrix element from reference THz envelope wavefunctions. The finite
energy-shell weight 1/dE and rounded subband offsets define a benchmark, not a continuum rate.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import json,itertools,collections,numpy as np
from scipy.constants import e,hbar,epsilon_0,m_e
from scipy.signal import fftconvolve
from scipy.sparse import coo_matrix
from scipy.integrate import solve_ivp
from r3 import D,CFG,eigen

def run(K=2,dE=.003,screen=10.):
    cfg=CFG['THz'];L=sum(cfg['th']);n=round(L/.05);M=9;z,_,E,v,ids,ds,*_=eigen(cfg,n,M,np.zeros(n));z=z*1e-9;dz=L/n*1e-9;w=v[:,ids];sub=E[ids]-E[ids].min();rounded=np.rint(sub/dE).astype(int);m=len(ids);kstep=np.sqrt(2*cfg['mw']*m_e*dE*e)/hbar;A=(2*np.pi/kstep)**2;states=np.array(list(itertools.product(range(m),range(-K,K+1),range(-K,K+1))));s=len(states);ener=rounded[states[:,0]]+states[:,1]**2+states[:,2]**2;groups=collections.defaultdict(list)
    for i,j in itertools.product(range(s),repeat=2):groups[(int(ener[i]+ener[j]),int(states[i,1]+states[j,1]),int(states[i,2]+states[j,2]))].append((i,j))
    P=np.column_stack([w[:,i]*w[:,j] for i,j in itertools.product(range(m),repeat=2)]);cache={}
    def matrix(q2):
        if q2 not in cache:
            Q=np.sqrt(q2*kstep**2+(1/(screen*1e-9))**2);ker=np.exp(-Q*dz*abs(np.arange(-len(z)+1,len(z))));conv=np.column_stack([fftconvolve(P[:,i],ker,mode='same') for i in range(m*m)]);V=e*e/(2*epsilon_0*cfg['es']*A*Q)/e*(P.T@conv);cache[q2]=(V+V.T)/2
        return cache[q2]
    a=[];b=[];c=[];d=[];rr=[];mix=0;max_mismatch=0.
    for group in groups.values():
        for (i,j),(k,l) in itertools.combinations(group,2):
            ai,ax,ay=states[i];bi,bx,by=states[j];ci,cx,cy=states[k];di,dx,dy=states[l];q2=int((cx-ax)**2+(cy-ay)**2);V=matrix(q2);amp=V[ci*m+ai,di*m+bi];rate=2*np.pi*e/hbar*amp**2/dE*1e-12
            if rate<1e-16:continue
            a.append(i);b.append(j+s);c.append(k);d.append(l+s);rr.append(rate);mix+=int(sorted([ai,bi])!=sorted([ci,di]));max_mismatch=max(max_mismatch,abs(sub[ai]+sub[bi]-sub[ci]-sub[di]+dE*(ax*ax+ay*ay+bx*bx+by*by-cx*cx-cy*cy-dx*dx-dy*dy)))
    a,b,c,d=np.array([a,b,c,d]);rr=np.array(rr);nch=len(rr);S=coo_matrix((np.r_[-np.ones(nch),-np.ones(nch),np.ones(nch),np.ones(nch)],(np.r_[a,b,c,d],np.tile(np.arange(nch),4))),shape=(2*s,nch)).tocsr();inv=np.stack([np.r_[np.ones(s,int),np.zeros(s,int)],np.r_[np.zeros(s,int),np.ones(s,int)],np.tile(states[:,1],2),np.tile(states[:,2],2),np.tile(ener,2)]);assert np.max(abs(inv@S))==0
    # Different nonequilibrium spin and subband occupations; no assumed thermal equilibrium.
    f0=np.r_[.24*np.exp(-.17*(states[:,1]-1)**2-.3*states[:,2]**2)*np.array([.3,.9,1.4,.2])[states[:,0]],.22*np.exp(-.22*(states[:,1]+1)**2-.15*states[:,2]**2)*np.array([1.4,.25,.8,.3])[states[:,0]]]
    def flux(f):
        x=f[a]*f[b]*(1-f[c])*(1-f[d]);y=f[c]*f[d]*(1-f[a])*(1-f[b]);return x,y
    def rhs(t,f):
        x,y=flux(f);return S@(rr*(x-y))
    def entropy(f):return float(-sum(f*np.log(f)+(1-f)*np.log1p(-f)))
    def prod(f):
        x,y=flux(f);return float(np.dot(rr*(x-y),np.log(x/y)))
    ts=np.linspace(0,10,21);sol=solve_ivp(rhs,[0,10],f0,t_eval=ts,rtol=1e-9,atol=1e-11);fine=solve_ivp(rhs,[0,10],f0,t_eval=ts,rtol=1e-11,atol=1e-13);assert sol.success and fine.success and np.min(fine.y)>0 and np.max(fine.y)<1
    ent=[entropy(f) for f in fine.y.T];assert min(np.diff(ent))>=-1e-9;err=float(np.max(abs(inv@fine.y-(inv@f0)[:,None])));x,y=flux(f0);ds0=float(np.dot(np.log((1-f0)/f0),rhs(0,f0)));pe=prod(f0);assert abs(ds0-pe)<1e-10 and err<1e-8
    return dict(states_per_spin=s,channels=nch,intersubband_channels=mix,energy_shell_eV=dE,integer_energies=rounded.tolist(),unrounded_subband_eV=sub.tolist(),max_rounded_event_physical_mismatch_eV=max_mismatch,screen_length_nm=screen,area_m2=A,rate_max_ps=float(max(rr)),rate_median_ps=float(np.median(rr)),entropy_initial=ent[0],entropy_final=ent[-1],entropy_production_initial_ps=pe,entropy_identity_error=abs(ds0-pe),entropy_production_final_ps=prod(fine.y[:,-1]),exact_invariant_matrix_residual=0,integration_invariant_defect=err,solver_tolerance_comparison=float(np.max(abs(sol.y-fine.y))),occupancy_range=[float(np.min(fine.y)),float(np.max(fine.y))],time_ps=ts.tolist(),entropy=ent)
if __name__=='__main__':
    out=run();(D/'r6_coulomb.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
