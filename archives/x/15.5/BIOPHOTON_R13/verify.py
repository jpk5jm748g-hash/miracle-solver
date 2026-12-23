#!/usr/bin/env python3
"""Reproducible finite-volume diffusion and independent analog photon transport.
All values are synthetic design inputs, not measured biological properties.
"""
from pathlib import Path
import json, csv
import numpy as np
from scipy.optimize import minimize
from scipy.stats import poisson, binom
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
(P/'figures').mkdir(exist_ok=True)
rng=np.random.default_rng(20261124)
shape=(4,4,3); coords=np.array(list(np.ndindex(shape))); N=len(coords)
index={tuple(p):i for i,p in enumerate(coords)}
L=np.zeros((N,N)); ports=[]
for i,p in enumerate(coords):
    for a in range(3):
        for d in (-1,1):
            q=p.copy();q[a]+=d
            if tuple(q) in index:
                L[i,i]+=1;L[i,index[tuple(q)]]-=1
            else:
                L[i,i]+=2;ports.append((i,a,d))
M=len(ports); C=np.zeros((M,N))
for r,(i,a,d) in enumerate(ports): C[r,i]=1
B=np.unique([i for i,a,d in ports]); I=np.setdiff1d(np.arange(N),B)
# vacuum Dirichlet diffusion benchmark; all distances in mm, h=1 mm
lam=np.array([450,550,650]); D=np.array([.2,.25,1/3]); ma=np.array([.08,.04,.02]); w=np.array([.40,.35,.25]); k=ma/D
NA=.5; throughput=.7; pde=.8; eta=NA**2*throughput*pde
As=[D[j]*L+ma[j]*np.eye(N) for j in range(3)]
inv=[np.linalg.solve(A,np.eye(N)) for A in As]
Hblocks=[eta*w[j]*2*D[j]*C@inv[j] for j in range(3)]; H=np.vstack(Hblocks)
ledger=[float(np.max(np.abs(2*D[j]*(C@inv[j]).sum(axis=0)+ma[j]*inv[j].sum(axis=0)-1))) for j in range(3)]
assert max(ledger)<1e-12 and H.min()>=0 and max(H.sum(axis=0))<=eta+1e-12
# Exact constructive two-band left inverse, using a top/bottom boundary neighbor for each interior voxel.
R=np.zeros((len(B),M))
for j,b in enumerate(B):
    hits=np.flatnonzero(C[:,b]); R[j,hits]=1/len(hits)
J=np.zeros((len(I),len(B)))
for j,i in enumerate(I):
    q=coords[i].copy();q[2]=0; b=index[tuple(q)]; J[j,np.where(B==b)[0][0]]=-1
Lbb=L[np.ix_(B,B)]; Lbi=L[np.ix_(B,I)]; Lib=L[np.ix_(I,B)]; Lii=L[np.ix_(I,I)]
assert np.array_equal(J@Lbi,np.eye(len(I)))

def recover(y):
    v1b=R@y[:M]/(2*eta*w[0]);v2b=R@y[M:2*M]/(2*eta*w[1]);
    delta=J@(-(Lbb+k[0]*np.eye(len(B)))@v1b+(Lbb+k[1]*np.eye(len(B)))@v2b)
    v1i=(-Lib@(v1b-v2b)-(Lii+k[1]*np.eye(len(I)))@delta)/(k[0]-k[1]);
    v=np.zeros(N);v[B]=v1b;v[I]=v1i
    return (L+k[0]*np.eye(N))@v
K=np.column_stack([recover(e) for e in np.eye(3*M)])
err=np.max(np.abs(K@H-np.eye(N))); assert err<1e-9
# exact rational certificate: identity over rationals from equations; verify using SymPy
import sympy as sy
Ls=sy.Matrix(L.astype(int)); Cs=sy.Matrix(C.astype(int)); Rs=sy.zeros(len(B),M)
for j,b in enumerate(B):
    hits=np.flatnonzero(C[:,b]);
    for a in hits: Rs[j,int(a)]=sy.Rational(1,len(hits))
Js=sy.Matrix(J.astype(int)); Bs=list(map(int,B)); Is=list(map(int,I))
ks=[sy.Rational(2,5),sy.Rational(4,25)]; es=sy.Rational(7,50); ws=[sy.Rational(2,5),sy.Rational(7,20)]
vs=[(Ls+ki*sy.eye(N)).inv() for ki in ks]; Hs=[2*es*wi*Cs*v for wi,v in zip(ws,vs)]
vb=[Rs*Cs*v for v in vs]; ds=Js*(-(Ls.extract(Bs,Bs)+ks[0]*sy.eye(len(B)))*vb[0]+(Ls.extract(Bs,Bs)+ks[1]*sy.eye(len(B)))*vb[1]);
vi=(-Ls.extract(Is,Bs)*(vb[0]-vb[1])-(Ls.extract(Is,Is)+ks[1]*sy.eye(len(I)))*ds)/(ks[0]-ks[1]);
assert vi==vs[0].extract(Is,list(range(N)))
assert vb[0]==vs[0].extract(Bs,list(range(N)))
assert Ls.extract(Bs,Is).rank()==len(I)
# Construct K itself over Q and certify a conservative perturbation radius.
zB=sy.zeros(len(B),M)
V1=Rs.row_join(zB)/(2*es*ws[0]); V2=zB.row_join(Rs)/(2*es*ws[1]);
deltaQ=Js*(-(Ls.extract(Bs,Bs)+ks[0]*sy.eye(len(B)))*V1+(Ls.extract(Bs,Bs)+ks[1]*sy.eye(len(B)))*V2)
intQ=(-Ls.extract(Is,Bs)*(V1-V2)-(Ls.extract(Is,Is)+ks[1]*sy.eye(len(I)))*deltaQ)/(ks[0]-ks[1])
V=sy.zeros(N,2*M)
for row,idx in enumerate(Bs): V[idx,:]=V1[row,:]
for row,idx in enumerate(Is): V[idx,:]=intQ[row,:]
KQ=(Ls+ks[0]*sy.eye(N))*V
assert KQ*Hs[0].col_join(Hs[1])==sy.eye(N)
assert sum(v*v for v in KQ)<44025**2

# synthetic source and Poisson count acquisition: one camera per band via sequential filters; each band gets T.
x=np.zeros(N);x[index[(1,1,1)]]=60;x[index[(3,2,1)]]=40
b=.005; T=3600.; s=H@x; mu=T*(s+b); counts=rng.poisson(mu); dark=rng.poisson(T*b,size=len(mu));
# known nominal background MLE; off counts retained for calibration, not used in fit
scale=100.; HH=H*scale
fun=lambda u: np.sum(T*(HH@u+b)-counts*np.log(T*(HH@u+b)))
jac=lambda u: HH.T@(T-counts/(HH@u+b))
fit=minimize(fun,np.full(N,.01),jac=jac,bounds=[(0,None)]*N,method='L-BFGS-B',options={'maxiter':5000,'ftol':1e-13,'gtol':1e-7})
xhat=fit.x*scale; linear=K@(counts/T-b)
assert fit.success,fit.message
F=T*H.T@(H/(s+b)[:,None]); eig=np.linalg.eigvalsh(F)
# conservative mean-square bound for exact linear estimator, known b; no Gaussian error assumption
mse=float(np.sum(K*K*(s+b)[None,:])/T)
# Known background exact one-sided Poisson test for one spatial ROI, 300 s on, 300 s off exact conditional test example.
test_t=300.; alpha=.01; bg=b*test_t
crit=int(poisson.ppf(1-alpha,bg))+1
from scipy.optimize import brentq
min_signal=brentq(lambda q:poisson.sf(crit-1,bg+q*test_t)-.95,0,1)
# Detector-scale benchmark: optical invariant requires magnification 0.8 at object NA 0.5.
# 50x50 pixels per 1-mm tile, 60 s frames; uniform irradiance within each tile is a declared model.
npix=2500; frame=60.; frames=int(T/frame); trials=npix*frames
b_dark=.00015*npix; cic=.0018; b_stray=.005; b_camera=b_dark+cic*npix/frame+b_stray
# Dark + stray photoelectrons Poisson; CIC modeled as independent Bernoulli per pixel per frame.
base=(b_dark+b_stray)*frame/npix
occupancy=base+s*frame/npix
prob=1-(1-cic)*np.exp(-occupancy)
ycam=rng.binomial(trials,prob); yblank=rng.binomial(trials,1-(1-cic)*np.exp(-base),size=len(s))
def cam_p(u):
    return -np.expm1(np.log1p(-cic)-base-(HH@u)*frame/npix)
def cam_fun(u):
    p=cam_p(u); return -np.sum(ycam*np.log(p)+(trials-ycam)*np.log1p(-p))
def cam_jac(u):
    p=cam_p(u); return HH.T@((trials-ycam/p)*frame/npix)
cf=minimize(cam_fun,np.full(N,.01),jac=cam_jac,bounds=[(0,None)]*N,method='L-BFGS-B',options={'maxiter':5000,'ftol':1e-13,'gtol':1e-7})
assert cf.success,cf.message
xc=cf.x*scale
# camera single-tile exact binomial hypothesis test, known blank model
n300=int(300/frame)*npix; pblank=1-(1-cic)*np.exp(-base)
crit_cam=int(binom.ppf(.99,n300,pblank))+1
min_cam=brentq(lambda q:binom.sf(crit_cam-1,n300,1-(1-cic)*np.exp(-base-q*frame/npix))-.95,0,2)
from scipy.constants import h,c,k as kb
from scipy.integrate import quad
bb=lambda nm: 2*np.pi*c/(nm*1e-9)**4/np.expm1(h*c/(nm*1e-9*kb*310))*1e-9*1e-4
bb_visible=quad(bb,400,700,epsabs=1e-30)[0]; bb_nir=quad(bb,1250,1290)[0]
from scipy.constants import epsilon_0,hbar
A_dip=(2*np.pi*c/(550e-9))**3*(3.33564e-30)**2/(3*np.pi*epsilon_0*hbar*c**3)
# Independent analog radiative transfer: isotropic scattering (g=0), vacuum boundary.
# Launch at center of interior voxel (1,1,1); compare escape and NA accepted, not a continuum error bound.
mcN=120000; mc=[]
for j in range(3):
    n=mcN; pos=np.tile([1.5,1.5,1.5],(n,1)); active=np.arange(n); absorbed=0; escaped=0; accepted=0
    ms=1/(3*D[j])-ma[j]; mt=ma[j]+ms; dims=np.array(shape)
    while len(active):
        z=rng.uniform(-1,1,len(active)); phi=rng.uniform(0,2*np.pi,len(active)); r=np.sqrt(1-z*z)
        direction=np.column_stack([r*np.cos(phi),r*np.sin(phi),z]); p=pos[active]
        dist=np.where(direction>0,(dims-p)/np.maximum(direction,1e-300),p/np.maximum(-direction,1e-300)); ax=dist.argmin(axis=1); edge=dist[np.arange(len(active)),ax]
        step=rng.exponential(1/mt,len(active)); exit_=step>=edge
        escaped+=int(exit_.sum()); cos=np.abs(direction[np.arange(len(active)),ax]); accepted+=int(np.sum(exit_ & (cos>=np.sqrt(1-NA**2))))
        stay=~exit_; ids=active[stay]; pos[ids]+=direction[stay]*step[stay,None]
        kill=rng.random(len(ids))<ma[j]/mt; absorbed+=int(kill.sum()); active=ids[~kill]
    assert absorbed+escaped==n
    ii=index[(1,1,1)]; pd=float((2*D[j]*C@inv[j])[:,ii].sum()); pa=accepted/n
    mc.append(dict(wavelength_nm=int(lam[j]),absorbed=absorbed,escaped=escaped,NA_accepted=accepted,escape_RTE=escaped/n,escape_diffusion=pd,accepted_RTE=pa,accepted_diffusion=pd*NA**2,accepted_95_Hoeffding=float(np.sqrt(np.log(2/.05)/(2*n)))))
# Figures
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(6.7,3.2)); sv1=np.linalg.svd(Hblocks[0],compute_uv=False); sv=np.linalg.svd(H,compute_uv=False); ax.semilogy(np.arange(1,N+1),np.maximum(sv1,1e-18),'o-',ms=3,label='450 nm only');ax.semilogy(np.arange(1,N+1),sv,'o-',ms=3,label='Three bands');ax.set(xlabel='Singular-value index',ylabel='Singular value');ax.legend();fig.tight_layout();fig.savefig(P/'figures/singular.pdf');plt.close(fig)
fig,axs=plt.subplots(2,3,figsize=(7,4.6),layout='constrained'); vmax=max(x.max(),xhat.max());
for z in range(3):
    for row,arr in enumerate([x,xhat]):
        im=axs[row,z].imshow(arr.reshape(shape)[:,:,z].T,origin='lower',vmin=0,vmax=vmax,cmap='magma');axs[row,z].set_title(('Truth' if row==0 else 'Poisson MLE')+f', z={z}');axs[row,z].set_xticks(range(4));axs[row,z].set_yticks(range(4));
fig.colorbar(im,ax=axs,label='photons/s per voxel',shrink=.75);fig.savefig(P/'figures/reconstruction.pdf');plt.close(fig)
fig,axs=plt.subplots(3,3,figsize=(6.8,6.4),layout='constrained'); vmax=max(x.max(),xhat.max(),xc.max());
for z in range(3):
    for row,arr in enumerate([x,xhat,xc]):
        im=axs[row,z].imshow(arr.reshape(shape)[:,:,z].T,origin='lower',vmin=0,vmax=vmax,cmap='magma');axs[row,z].set_title(['Truth','Low-background MLE','EMCCD-model MLE'][row]+f', z={z}',fontsize=9);axs[row,z].set_xticks(range(4));axs[row,z].set_yticks(range(4));
fig.colorbar(im,ax=axs,label='photons/s per voxel',shrink=.75);fig.savefig(P/'figures/reconstruction.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.5,3.2)); ax.plot(lam,[m['escape_diffusion'] for m in mc],'o-',label='Diffusion escape');ax.plot(lam,[m['escape_RTE'] for m in mc],'s-',label='Analog RTE escape');ax.plot(lam,[m['accepted_diffusion'] for m in mc],'o--',label='Diffusion + Lambertian NA');ax.errorbar(lam,[m['accepted_RTE'] for m in mc],yerr=[m['accepted_95_Hoeffding'] for m in mc],fmt='s--',label='Analog RTE + NA');ax.set(xlabel='Wavelength (nm)',ylabel='Probability',ylim=(0,1));ax.legend(ncol=2,fontsize=8);fig.tight_layout();fig.savefig(P/'figures/transport.pdf');plt.close(fig)
# Optical system block schematic, not measured CAD
from matplotlib.patches import Circle,Rectangle,FancyArrowPatch
fig,ax=plt.subplots(figsize=(7,3.6));ax.set(xlim=(0,12),ylim=(0,6),aspect='equal');ax.axis('off');ax.add_patch(Circle((2.7,3),2.25,fill=False,lw=2));ax.add_patch(Circle((2.7,3),1.55,fill=False,lw=1.5));ax.add_patch(Rectangle((2.08,2.38),1.24,1.24,fill=False,lw=1.7));ax.text(2.7,3,'4 mm\nphantom',ha='center',va='center',fontsize=8);ax.text(2.7,.4,'Annular support / side relays\nTop & bottom relays out of plane',ha='center',fontsize=8)
for a in np.arange(4)*np.pi/2:
    u=np.array([np.cos(a),np.sin(a)]); p0=np.array([2.7,3])+u*.85;p1=np.array([2.7,3])+u*1.9;ax.add_patch(FancyArrowPatch(p0,p1,arrowstyle='-|>',mutation_scale=12));
for xx,ww,txt in [(5.2,1.65,'Image-preserving\nrelay + baffles'),(7.15,1.65,'450 / 550 / 650\nnm filter wheel'),(9.1,2.45,'Cooled EMCCD\n+ count electronics')]:
    ax.add_patch(Rectangle((xx,2.3),ww,1.4,fill=False,lw=1.4));ax.text(xx+ww/2,3,txt,ha='center',va='center',fontsize=8)
for x0,x1 in [(4.95,5.2),(6.85,7.15),(8.8,9.1)]: ax.annotate('',xy=(x1,3),xytext=(x0,3),arrowprops={'arrowstyle':'->'})
ax.text(8.5,4.5,'Light-tight enclosure; shutters; reference port',ha='center',fontsize=9);ax.text(8.5,1.15,'Optional calibrated polarization-swap loop (bypassable)',ha='center',fontsize=8);fig.tight_layout();fig.savefig(P/'figures/design.pdf');plt.close(fig)
np.savez_compressed(P/'benchmark.npz',H=H,K=K,x=x,xhat=xhat,xhat_camera=xc,camera_counts=ycam,camera_dark=yblank,counts=counts,dark=dark,coords=coords,ports=ports,wavelength_nm=lam,D=D,mu_a=ma,weights=w,background=b,exposure_s=T)
res=dict(N=N,ports=M,channels=3*M,boundary=len(B),interior=len(I),rank_single=int(np.linalg.matrix_rank(Hblocks[0])),rank_all=int(np.linalg.matrix_rank(H)),sigma_max=float(sv[0]),sigma_min=float(sv[-1]),condition=float(sv[0]/sv[-1]),left_inverse_residual=float(err),left_inverse_frobenius=float(np.linalg.norm(K)),ledger_residual=ledger,eta=eta,eff_min=float(H.sum(axis=0).min()),eff_max=float(H.sum(axis=0).max()),source_count_rates_by_band=[float(a@x @ np.ones(M)) for a in Hblocks],total_counts=int(counts.sum()),source_detected_rate=float(s.sum()),mean_background_rate=float(len(mu)*b),mle_rel_l2=float(np.linalg.norm(xhat-x)/np.linalg.norm(x)),linear_rel_l2=float(np.linalg.norm(linear-x)/np.linalg.norm(x)),mle_total=float(xhat.sum()),mle_max_index=coords[xhat.argmax()].tolist(),mle_top4=[{'index':coords[i].tolist(),'rate':float(xhat[i])} for i in np.argsort(xhat)[-4:][::-1]],fisher_min=float(eig[0]),fisher_max=float(eig[-1]),linear_rms_bound=float(np.sqrt(mse)),linear_95_bound=float(np.sqrt(mse/.05)),poisson_critical=crit,poisson_size=float(poisson.sf(crit-1,bg)),poisson_95_signal_rate=float(min_signal),mc=mc,camera=dict(pixels_per_port=npix,frame_s=frame,frames_per_band=frames,background_nominal=b_camera,background_dark=b_dark,background_CIC=cic*npix/frame,background_stray=b_stray,max_pixel_occupancy=float(prob.max()),counts=int(ycam.sum()),mle_rel_l2=float(np.linalg.norm(xc-x)/np.linalg.norm(x)),mle_total=float(xc.sum()),mle_top4=[{'index':coords[i].tolist(),'rate':float(xc[i])} for i in np.argsort(xc)[-4:][::-1]],critical_count_300s=crit_cam,minimum_signal_rate_95=min_cam,test_size=float(binom.sf(crit_cam-1,n300,pblank))),blackbody_310K_400_700_per_cm2_s=bb_visible,blackbody_310K_1250_1290_per_cm2_s=bb_nir,dipole_1D_550nm_A_s=A_dip,exact_rational_certificate=True,certified_left_inverse_norm_upper=44025,certified_sigma_min_lower=1/44025,exposure_per_band_s=T,seed=20261124)
(P/'results.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
