#!/usr/bin/env python3
"""V6 synthetic checks; numerical samples do not certify continuum survival."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm, eigvalsh
from scipy.sparse.linalg import expm_multiply
from math import comb,ceil,log,exp
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
rng=np.random.default_rng(20261124)
L=16.; D=.5; g=R=ga=gaR=1.; gr=.45; P=2.4; rho=1.4; n0=1.; G=2.4; kap=.1; eta=.4
q=15*np.pi/16; shift=np.pi/L; mu=D*q*q+g*rho+gr*n0
out={'scope':'Synthetic dimensionless tests; analytical continuum proof is separate.'}
# Exact stationary OU transitions at knots; same interpolated path on two grids.
T=24.; knots=np.linspace(0,T,1201); a=.9; sigma=.006
ou=np.zeros((len(knots),2)); ou[0]=rng.normal(0,sigma,2)
decay=np.exp(-a*(knots[1]-knots[0]))
for i in range(1,len(knots)): ou[i]=decay*ou[i-1]+sigma*np.sqrt(1-decay**2)*rng.normal(size=2)
times=np.linspace(0,T,241)
def integrate(N):
    x=L*np.arange(N)/N; k=2*np.pi*np.fft.fftfreq(N,L/N); k1=2*np.pi/L
    lh=-1j*(D*(k+q)**2-mu)-kap*k*k
    lv=-1j*(D*(k+q+shift)**2-mu)-kap*(k+shift)**2-eta/2
    h0=np.sqrt(rho)*(1+.002*np.cos(k1*x)); v0=.005*np.exp(1j*k1*x); r0=n0+.003*np.sin(k1*x)
    sin1=np.sin(k1*x); cos1=np.cos(k1*x); sin2=np.sin(2*k1*x); cos2=np.cos(2*k1*x)
    def rhs(t,y):
        h=y[:N]; v=y[N:2*N]; n=y[2*N:].real; den=abs(h)**2+abs(v)**2
        pump=P+.015*(np.cos(.71*t)*cos1+np.cos(np.sqrt(2)*t)*sin2+np.cos(np.sqrt(3)*t))
        V=.007*np.sin(np.sqrt(3)*t)*cos2+np.interp(t,knots,ou[:,0])*sin1+np.interp(t,knots,ou[:,1])*cos2
        f=-1j*(g*den+gr*n+V)+.5*(R*n-ga)
        return np.r_[np.fft.ifft(lh*np.fft.fft(h))+f*h,np.fft.ifft(lv*np.fft.fft(v))+f*v,(pump-(gaR+R*den)*n).astype(complex)]
    sol=solve_ivp(rhs,[0,T],np.r_[h0,v0,r0],method='DOP853',t_eval=times,rtol=1e-8,atol=1e-10,max_step=.025)
    assert sol.success,sol.message
    hh=sol.y[:N].T; vv=sol.y[N:2*N].T; nn=sol.y[2*N:].T.real
    ph=np.angle(np.mean(hh,axis=1)); rms=np.sqrt(np.mean(abs(hh*np.exp(-1j*ph[:,None])-np.sqrt(rho))**2+abs(vv)**2+(nn-n0)**2,axis=1))
    mn=np.min(abs(hh)**2,axis=1); winds=np.sum(np.angle(np.roll(hh,-1,axis=1)*hh.conj()),axis=1)/(2*np.pi)+7.5
    return rms,mn,winds,sol.nfev
f32=integrate(32);f48=integrate(48)
assert np.min(f48[1])>1.2 and np.max(abs(f48[2]-7.5))<1e-10
out['spatial_forcing']={'N32_min_sampled_density':float(min(f32[1])),'N48_min_sampled_density':float(min(f48[1])),'max_abs_rms_difference':float(max(abs(f32[0]-f48[0]))),'max_abs_min_density_difference':float(max(abs(f32[1]-f48[1]))),'max_sampled_winding_error':float(max(abs(f48[2]-7.5))), 'T':T,'OU_knots':len(knots),'nfev':[f32[3],f48[3]],'OU_interpolation':'piecewise linear between exact stationary OU samples'}
fig,axs=plt.subplots(2,1,figsize=(7.2,5),sharex=True)
axs[0].plot(times,f48[0],label='48 points');axs[0].plot(times,f32[0],'--',label='32 points');axs[0].set_ylabel('Phase-aligned RMS');axs[0].legend()
axs[1].plot(times,f48[1],label='48 points');axs[1].plot(times,f32[1],'--',label='32 points');axs[1].set_ylabel('Min. sampled density');axs[1].set_xlabel('Dimensionless time')
for ax in axs:ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(root/'figures/v6_spatial_forcing.pdf');plt.close(fig)
# Counting law: exact Gillespie events, including spontaneous scattering and cap.
Tn=2.; tgrid=np.linspace(0,Tn,81); initial=np.array([.8,.7]); Bcap=initial.sum()+P*Tn+1.
zref=solve_ivp(lambda t,z: [(R*z[1]-ga)*z[0],P-(gaR+R*z[0])*z[1]],[0,Tn],initial,t_eval=tgrid,rtol=2e-12,atol=2e-14).y.T
sizes=[40,160,640]; nrep=160; summaries=[]
for K in sizes:
    runs=np.empty((nrep,len(tgrid),2)); cap=int(np.ceil(K*Bcap))+1
    for rep in range(nrep):
        u,v=map(int,np.rint(K*initial)); t=0.; it=0
        while it<len(tgrid):
            pump=K*P if u+v<cap else 0.; l1=ga*u; l2=gaR*v; sc=R*(u+1)*v/K; total=pump+l1+l2+sc
            nxt=t+rng.exponential(1/total)
            while it<len(tgrid) and tgrid[it]<nxt:runs[rep,it]=(u/K,v/K);it+=1
            if it==len(tgrid):break
            r=rng.random()*total
            if r<pump:v+=1
            elif r<pump+l1:u-=1
            elif r<pump+l1+l2:v-=1
            else:u+=1;v-=1
            assert u>=0 and v>=0 and u+v<=cap
            t=nxt
    if K==sizes[0]:plot_sample=runs.copy()
    err=np.linalg.norm(runs[:,-1]-zref[-1],axis=1)
    summaries.append({'K':K,'replicates':nrep,'endpoint_RMSE':float(np.sqrt(np.mean(err**2))),'mean_endpoint':runs[:,-1].mean(axis=0).tolist(),'deterministic_endpoint':zref[-1].tolist()})
assert summaries[-1]['endpoint_RMSE']<summaries[0]['endpoint_RMSE']
out['counting_limit']=summaries
fig,axs=plt.subplots(1,2,figsize=(7.4,3.55))
for col,label in enumerate(['Polariton','Reservoir']):
    p10,p90=np.quantile(plot_sample[:,:,col],[.1,.9],axis=0)
    axs[0].fill_between(tgrid,p10,p90,alpha=.17);axs[0].plot(tgrid,zref[:,col],label=label+' ODE');axs[0].plot(tgrid,plot_sample[:,:,col].mean(axis=0),'--',lw=1)
axs[0].set(xlabel='Time',ylabel='Density',title='K=40: 10-90% intervals');axs[0].legend(fontsize=8)
errs=np.array([s['endpoint_RMSE'] for s in summaries]);axs[1].loglog(sizes,errs,'o-',label='Monte Carlo RMSE');axs[1].loglog(sizes,errs[0]*np.sqrt(sizes[0]/np.array(sizes)),'--',label='$K^{-1/2}$ reference');axs[1].set(xlabel='Population scale K',ylabel='Endpoint RMS error');axs[1].legend(fontsize=8)
for ax in axs:ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(root/'figures/v6_counting_limit.pdf');plt.close(fig)
# Full and projected two-band quantum evolution in a total occupation cutoff.
N=3; states=[(n,m) for n in range(N+1) for m in range(N+1-n)]; index={v:i for i,v in enumerate(states)}; dim=len(states)
a1=np.zeros((dim,dim),complex); a2=a1.copy()
for i,(n,m) in enumerate(states):
    if n:a1[index[n-1,m],i]=np.sqrt(n)
    if m:a2[index[n,m-1],i]=np.sqrt(m)
ib=[index[n,0] for n in range(N+1)]; iq=[i for i in range(dim) if i not in ib]
C=np.sqrt(.6);X=np.sqrt(.4); c=C*a1-X*a2; b=X*a1+C*a2; Hfree=2*(a2.conj().T@a2)
def lind(H,jumps):
    I=np.eye(H.shape[0]); A=-1j*(np.kron(I,H)-np.kron(H.T,I))
    for J in jumps:
        B=J.conj().T@J;A+=np.kron(J.conj(),J)-.5*np.kron(I,B)-.5*np.kron(B.T,I)
    return A
ptime=np.linspace(0,2,61); rec=[]; fig,ax=plt.subplots(figsize=(6.7,3.6))
for gx,kc,gxloss in [(.06,.2,.35),(0.,.2,.2)]:
    H=Hfree+.5*gx*(b@b).conj().T@(b@b); jumps=[np.sqrt(kc)*c,np.sqrt(gxloss)*b]
    redH=H[np.ix_(ib,ib)]; redJ=[J[np.ix_(ib,ib)] for J in jumps]
    state0=np.zeros((dim,dim));state0[index[N,0],index[N,0]]=1;r0=state0[np.ix_(ib,ib)]
    full=expm_multiply(lind(H,jumps),state0.flatten(order='F'),start=0,stop=2,num=len(ptime));red=expm_multiply(lind(redH,redJ),r0.flatten(order='F'),start=0,stop=2,num=len(ptime))
    Hleak=abs(gx)*np.sqrt(X**6*C**2*N*(N-1)**2+.5*X**4*C**4*N*(N-1)); direct=np.linalg.norm(H[np.ix_(iq,ib)],2)
    assert abs(Hleak-direct)<1e-14
    E=2*Hleak+abs(gxloss-kc)*abs(X*C)*np.sqrt(N); trace=[];mind=1.
    for F,A in zip(full,red):
        F=F.reshape(dim,dim,order='F'); Ered=np.zeros_like(F);Ered[np.ix_(ib,ib)]=A.reshape(N+1,N+1,order='F');d=F-Ered;trace.append(np.sum(abs(eigvalsh((d+d.conj().T)/2))));mind=min(mind,float(eigvalsh((F+F.conj().T)/2).min()))
        assert abs(np.trace(F)-1)<1e-12 and abs(np.trace(Ered)-1)<1e-12
    err=np.asarray(trace);bd=np.minimum(2,ptime*E);assert np.all(err<=bd+1e-12)
    rec.append({'gx':gx,'cavity_loss':kc,'exciton_loss':gxloss,'E_LP':float(E),'max_trace_error':float(max(err)),'max_excess_over_bound':float(max(err-bd)),'minimum_full_density_matrix_eigenvalue':mind,'H_leak_formula_error':float(abs(Hleak-direct))})
    ax.plot(ptime,err,label='Full vs reduced' if gx else 'Exact invariant case')
    if gx:ax.plot(ptime,bd,'--',label='Analytic trace-norm bound')
ax.set(xlabel='Time',ylabel='Trace-norm error');ax.legend(fontsize=8);ax.grid(alpha=.2);fig.tight_layout();fig.savefig(root/'figures/v6_projection.pdf');plt.close(fig)
out['lower_band_projection']=rec
# Symbolic and numerical impulse-response tomography.
u,bk,ak,rp,grs,gas,Gs=sp.symbols('u b a r g_R gamma Gamma');Ms=sp.Matrix([[-u,bk,rp],[-ak,-u,-grs],[-gas,0,-Gs]])
h2=-(u+Gs)*rp-bk*grs
assert sp.expand((Ms**2)[0,2]-h2)==0
assert sp.expand((Ms**3)[0,2]-(-u*h2+bk*(-ak*rp+(u+Gs)*grs)+rp*(Gs**2-gas*rp)))==0
def M(k):return np.array([[-kap*k*k-1j*2*D*q*k,2*D*rho*k*k,R*rho],[-g-D*k*k/(2*rho),-kap*k*k-1j*2*D*q*k,-gr],[-ga,0,-G]],complex)
k=2*np.pi/L; mk=M(k); m0=M(0)
def moments(MM,j):return np.linalg.matrix_power(MM,j)[0,2]
def reconstruct(d01,d02,dk2,dk3):
    uk=kap*k*k+1j*2*D*q*k; bk=2*D*rho*k*k;r=d01;GG=-d02/r; grr=-(dk2+(uk+GG)*r)/bk
    gg=(-uk*dk2+bk*(uk+GG)*grr+r*(GG**2-ga*r)-dk3)/(bk*r)-D*k*k/(2*rho)
    return np.array([r/rho,GG-r,grr,gg])
target=np.array([R,gaR,gr,g]); exact=reconstruct(moments(m0,1),moments(m0,2),moments(mk,2),moments(mk,3)); err=float(max(abs(exact-target)));assert err<1e-12
hsteps=np.logspace(-4,-1.5,30); delta=1e-13; fd_err=[]; fd_bd=[]; param_err=[]
for h in hsteps:
    vals=[]
    for MM,j in [(m0,1),(m0,2),(mk,2),(mk,3)]:
        sample=np.array([expm(i*h*MM)[0,2] for i in range(j+1)])+delta*np.exp(1j*rng.uniform(0,2*np.pi,j+1))
        val=sum((-1)**(j-i)*comb(j,i)*sample[i] for i in range(j+1))/h**j;norm=np.linalg.norm(MM,2);bound=.5*j*h*norm**(j+1)*np.exp(j*h*norm)+2**j*delta/h**j
        e=abs(val-moments(MM,j));assert e<=bound+1e-10;vals.append(val)
        if MM is mk and j==3:fd_err.append(e);fd_bd.append(bound)
    param_err.append(max(abs(reconstruct(*vals)-target)))
out['tomography']={'symbolic_h2_h3':'PASS','exact_max_parameter_abs_error':err,'forward_difference_bound_test_count':int(4*len(hsteps)),'best_sampled_parameter_error':float(min(param_err)), 'noise_bound':delta}
fig,axs=plt.subplots(1,2,figsize=(7.4,3.55)); ts=np.linspace(0,3,151)
axs[0].plot(ts,[expm(t*m0)[0,2].real for t in ts],label='$k=0$'); axs[0].plot(ts,[expm(t*mk)[0,2].real for t in ts],label='Re, $k=2\\pi/L$');axs[0].plot(ts,[expm(t*mk)[0,2].imag for t in ts],'--',label='Im, $k=2\\pi/L$');axs[0].set(xlabel='Time',ylabel='Density response');axs[0].legend(fontsize=8)
axs[1].loglog(hsteps,fd_err,label='3rd derivative error');axs[1].loglog(hsteps,fd_bd,'--',label='Analytic bound');axs[1].set(xlabel='Sampling step',ylabel='Absolute error');axs[1].legend(fontsize=8)
for ax in axs:ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(root/'figures/v6_tomography.pdf');plt.close(fig)
m=2;aa=1.;sigma_ratio=16.;time=100.;prob=min(1.,6*m*ceil(time/(log(2)/(2*aa)))*exp(-sigma_ratio**2/8))
out['survival_ratio_example']={'b_over_sigma':sigma_ratio,'m':m,'a_max':aa,'T':time,'upper_failure_probability':prob,'scope':'illustrative ratio, not calibrated physical amplitude'}
(root/'results/v6_robust_micro.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
