"""3D rectangular package spectral heat solver, analytic truncation majorant,
exact ideal rectangular guide with first-order conductor loss, simultaneous tolerance and reliability theorem examples."""
import json,itertools
import numpy as np
from scipy.constants import e,k as kB,c,mu_0,epsilon_0,h
from scipy.stats import qmc
from r3 import CFG,eigen,D

def coeff(L,a,b,N,diri=False):
    if diri:
        k=(np.arange(N)+.5)*np.pi/L;f=np.sqrt(2/L)*(np.cos(k*a)-np.cos(k*b))/(k*(b-a))
    else:
        k=np.arange(N)*np.pi/L;f=np.zeros(N);f[0]=1/np.sqrt(L);f[1:]=np.sqrt(2/L)*(np.sin(k[1:]*b)-np.sin(k[1:]*a))/(k[1:]*(b-a))
    return k,f*f

def thermal(Nx,Ny,Nz,tag):
    X,Y,Z=500e-6,3e-3,120e-6;wx,wy,wz=(12e-6,2.8e-3,3.588e-6) if tag=='midIR' else (100e-6,2.8e-3,10e-6);kx,ky,kz=68.,68.,45.
    xx,a=coeff(X,(X-wx)/2,(X+wx)/2,Nx);yy,b=coeff(Y,(Y-wy)/2,(Y+wy)/2,Ny);zz,d=coeff(Z,Z-wz,Z,Nz,True)
    lam=kx*xx[:,None,None]**2+ky*yy[None,:,None]**2+kz*zz[None,None,:]**2;R=float(np.sum(a[:,None,None]*b[None,:,None]*d[None,None,:]/lam));S=np.array([1/wx,1/wy,1/wz]);tail=np.maximum(0,S-np.array([sum(a),sum(b),sum(d)]));l0=kz*(np.pi/(2*Z))**2;mins=np.array([kx*(Nx*np.pi/X)**2+l0,ky*(Ny*np.pi/Y)**2+l0,kz*((Nz+.5)*np.pi/Z)**2]);rem=float(sum(tail/S/mins)*np.prod(S))
    return dict(tag=tag,terms=[Nx,Ny,Nz],R_lower_float=R,R_upper_float=R+rem,tail=rem,feedback_slope_limit_WK=1/(R+rem),dimensions_m=[X,Y,Z],source_m=[wx,wy,wz],conductivity=[kx,ky,kz],lowest_operator_eigen_Wm3K=l0)

def guide(w,f):
    nr=3.6;eta=np.sqrt(mu_0/epsilon_0)/nr;omega=2*np.pi*f;k=omega*nr/c;kc=np.pi/w;beta=np.sqrt(k*k-kc*kc);b=10e-6;Rs=np.sqrt(np.pi*f*mu_0/4.1e7);loss=Rs*(2*k*k/(omega*mu_0*beta*b)+4*kc*kc/(omega*mu_0*beta*w));return dict(width_um=w*1e6,frequency_THz=f/1e12,cutoff_THz=c/(2*w*nr)/1e12,alpha_cm=loss/100,phase_neff=beta*c/omega,group_velocity_m_s=c/nr*beta/k)

def tolerance(tag):
    cfg=CFG[tag];L=sum(cfg['th']);M=7 if tag=='midIR' else 9;n=round(L/.05);B=eigen(cfg,n,M,np.zeros(n));z,V,E,v,ids,ds,qual,err,dz=B;lo,hi=cfg['target'];pair=max((abs(np.dot(v[:,a]*z,v[:,b])),a,b) for a in ids for b in ids if lo<E[a]-E[b]<hi);_,u,l=pair;idx=[u,l];nom=E[u]-E[l];delta=.1;eps=delta/min(cfg['th']);smin,smax=1-eps,1+eps;C=cfg['field']*M*L/2;Dpot=cfg['field']*M*len(cfg['th'])*delta/2
    # general form comparison uses conservative total absolute displacement bound M*nlayer*delta (not half)
    Dpot*=2;amin=min(1/smax,smin)/smax;amax=max(1/smin,smax)/smin
    bounds=[(amin*(E[i]+C)-C-Dpot,amax*(E[i]+C)-C+Dpot) for i in idx];gap_interval=[max(0,bounds[0][0]-bounds[1][1]),bounds[0][1]-bounds[1][0]]
    dirs=list(itertools.product([-1.,1.],repeat=4)) if tag=='THz' else 2*qmc.Sobol(len(cfg['th']),scramble=False).random_base2(5)-1;rows=[]
    for signs in dirs:
        cp=cfg.copy();cp['th']=cfg['th']+delta*np.array(signs);n2=round(sum(cp['th'])/.05);zz,VV,EE,vv,ii,dd,qq,er,dzz=eigen(cp,n2,M,np.zeros(n2));ps=[(abs(np.dot(vv[:,a]*zz,vv[:,b])),a,b) for a in ii for b in ii if lo-.005<EE[a]-EE[b]<hi+.005]
        if ps:
            dip,a,b=max(ps);rows.append(dict(signs=list(signs),gap_meV=float((EE[a]-EE[b])*1000),dip_nm=float(dip)))
    return dict(tag=tag,delta_nm=delta,nominal_gap_meV=nom*1000,nominal_discrete_pair_form_bound_meV=[x*1000 for x in gap_interval],scope='continuous form inequality conditional on exact nominal eigenvalues; numbers substitute nominal finite-difference eigenvalues, not a validated continuum enclosure; selected-pair samples may change state identity',cases=rows)
if __name__=='__main__':
    result={'thermal':[thermal(*n,tag) for tag in ['midIR','THz'] for n in [(64,32,48),(128,48,96),(256,64,128)]],'guide':[guide(w*1e-6,4.036e12) for w in [50,100,200]],'tolerance':[tolerance(tag) for tag in ['midIR','THz']],'reliability_examples':[{'total_device_hours':x,'zero_failure_95pct_MTTF_lower_hours':x/(-np.log(.05))} for x in [1e5,1e6,3e6]],'arrhenius_example':{'Ea_eV':1.2,'T1_K':300,'T2_K':350,'rate_ratio':float(np.exp(1.2*e/kB*(1/300-1/350)))}}
    (D/'r3_thermal.json').write_text(json.dumps(result,indent=2));print(result['thermal'],result['guide'],[(x['tag'],len(x['cases']),x['nominal_discrete_pair_form_bound_meV']) for x in result['tolerance']],flush=True)
