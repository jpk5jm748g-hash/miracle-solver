"""R06: exact rational certificates and independent local floating-point diagnostics.
Run from the extracted package directory. No external services.
"""
from fractions import Fraction as F
from math import comb, ceil, log, pi
from pathlib import Path
import json, sys, platform
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent

def cdf(r,k,p):
    return sum((F(comb(r,j))*p**j*(1-p)**(r-j) for j in range(min(k,r+1))),F(0))

def scan_certificate():
    P=4096; risk=F(1,100)
    s0=F('0.50249'); a0=F('0.015434'); f0=F('0.000001124')
    bad=F('0.0001'); fault=F('0.00001'); bad_count=F('0.0002')
    s=(1-bad)*s0-fault; a=a0+bad_count; f=f0+bad+fault
    for r in range(1,100):
        feasible=[]
        for k in range(1,r+1):
            pf=1-cdf(r,k,f); pm=cdf(r,k,s)
            if max(pf,pm)*P<=risk: feasible.append((k,pf,pm))
        if feasible: break
    assert r==28 and len(feasible)==1 and feasible[0][0]==3
    k,pf,pm=feasible[0]
    Et=sum((cdf(i,k,s) for i in range(r)),F(0))
    assert Et<=F(k)/s
    assert a*Et<F('0.094')
    assert max(pf,pm)*P<F('0.005522')
    time=F(P*r*96*3,299792458)
    E=F('6.62607015e-34')*299792458/F('780e-9')
    data={"pixels":P,"family_risk_target":str(risk),"s":str(s),"a":str(a),"f":str(f),"repetitions":r,"threshold":k,
          "false_pixel_upper":float(pf),"miss_pixel_upper":float(pm),"family_error_upper":float(P*max(pf,pm)),
          "expected_trials_opaque_upper":float(Et),"expected_absorbed_opaque_upper":float(a*Et),
          "expected_absorbed_energy_opaque_J_upper":float(a*Et*E),"dwell_only_max_s":float(time),
          "certification":"Exact Fraction evaluation; all r<28 and all thresholds enumerated for the separate per-pixel risk allocation."}
    # exact fractions preserved separately, since these are large rational witnesses
    data['exact_false_pixel']=str(pf); data['exact_miss_pixel']=str(pm); data['exact_expected_trials']=str(Et)
    # Monte Carlo diagnostic at illustrative endpoint probabilities, not physical detector data.
    rng=np.random.default_rng(20261212); yy,xx=np.indices((64,64)); truth=((xx-31.5)**2+(yy-31.5)**2<22**2)&~((abs(xx-31.5)<4)|(abs(yy-31.5)<4))
    shots=np.zeros_like(xx); hits=np.zeros_like(xx); absorbed=np.zeros_like(xx)
    for j in range(r):
        active=hits<k; shots+=active
        isbad=rng.random(truth.shape)<float(bad); df=rng.random(truth.shape)<float(fault)
        u=rng.random(truth.shape); good=~isbad
        # Good opaque: mutually exclusive successful no-absorption / one absorption / other.
        hit=np.where(truth,good&(u<float(s0))&~df, isbad|df|(good&(u<float(f0))))
        ab=np.where(truth, np.where(isbad,2,((u>=float(s0))&(u<float(s0+a0))).astype(int)),0)
        hits+=active&hit; absorbed+=active*ab
    recon=hits>=k
    np.savez_compressed(ROOT/'r06_scan_data.npz',truth=truth,reconstruction=recon,shots=shots,absorbed=absorbed,hits=hits)
    data['simulation']={"seed":20261212,"opaque_pixels":int(truth.sum()),"wrong_pixels":int((recon!=truth).sum()),"launched_trials":int(shots.sum()),"absorbed_photons":int(absorbed.sum()),"mean_absorbed_per_opaque_pixel":float(absorbed.sum()/truth.sum()),"model":"Synthetic categorical endpoint instrument; not wave-optical or experimental data."}
    fig,axs=plt.subplots(1,4,figsize=(11,3),layout='constrained')
    for ax,im,title in zip(axs,[truth,recon,shots,absorbed],['Synthetic object','Threshold reconstruction','Trials per pixel','Absorbed photons']):
        p=ax.imshow(im,cmap='viridis' if im.dtype!=bool else 'gray',interpolation='nearest'); ax.set_title(title,fontsize=10); ax.set_xticks([]); ax.set_yticks([])
        if im.dtype!=bool: fig.colorbar(p,ax=ax,shrink=.65)
    fig.suptitle('R06: simulated sequential binary scan (not measured data)',fontsize=12)
    fig.savefig(ROOT/'r06_scan.pdf'); plt.close(fig)
    return data

def tmsv_certificate():
    eta=F(3,5); ell=1-eta; rows=[]
    for v in (1,10,100,1000,10000):
        V=F(v); r=V/(1+V); z=r*eta; mu=ell*V
        # loss-count geometric law times conditional negative-binomial variance
        phase=4*eta*V*(1+V)/(1+ell*V); loss=V/(ell*(1+ell*V))
        normphi=phase*ell/(4*eta*V); normloss=loss*eta*ell/V
        assert normphi+normloss==1
        # independent exact finite sum over l=0,...,L; analytic geometric tail
        L=25; u=mu/(1+mu)
        moment=sum(((l+1)*(1-u)*u**l for l in range(L+1)),F(0))
        tail=u**(L+1)*(F(L+2)+mu)
        assert moment+tail==1+mu
        assert 4*z/(1-z)**2*(moment+tail)==phase
        rows.append({"V":v,"normalized_phase_FI":float(normphi),"normalized_loss_FI":float(normloss),"exact_sum":str(normphi+normloss)})
    # direct complex vector test: two samples, intermediate common unitary, fresh environments
    K=5; dim=K+1; rng=np.random.default_rng(6); eta0=float(eta); phi=.37; ell0=1-eta0
    W=np.zeros((dim,dim,dim),complex); dW=np.zeros_like(W); pW=np.zeros_like(W)
    for n in range(dim):
        for l in range(n+1):
            k=n-l; w=np.sqrt(comb(n,l))*eta0**(k/2)*ell0**(l/2)*np.exp(1j*k*phi)
            W[k,l,n]=w; dW[k,l,n]=w*(k/(2*eta0)-l/(2*ell0)); pW[k,l,n]=1j*w*(k-l*eta0/ell0)
    x=rng.normal(size=dim)+1j*rng.normal(size=dim); x/=np.linalg.norm(x)
    z=rng.normal(size=(dim,dim))+1j*rng.normal(size=(dim,dim)); U=np.linalg.qr(z)[0]
    state=np.einsum('abn,n->ab',W,x)
    de=np.einsum('abn,n->ab',dW,x); dp=np.einsum('abn,n->ab',pW,x)
    X=U@state; DE=U@de; DP=U@dp
    final=np.einsum('abn,nc->abc',W,X)
    de2=np.einsum('abn,nc->abc',dW,X)+np.einsum('abn,nc->abc',W,DE)
    dp2=np.einsum('abn,nc->abc',pW,X)+np.einsum('abn,nc->abc',W,DP)
    V=float(np.dot(np.arange(dim),abs(x)**2)+np.dot(np.arange(dim),np.sum(abs(X)**2,axis=1)))
    relation=float(np.linalg.norm(dp2-2j*eta0*de2)); normerr=abs(4*np.vdot(de2,de2).real-V/(eta0*ell0)); orth=float(abs(np.vdot(final,de2)))
    assert max(relation,normerr,orth)<1e-12
    # Random accessible projective measurement (environment traced out).
    Q=np.linalg.qr(rng.normal(size=(dim,dim))+1j*rng.normal(size=(dim,dim)))[0]
    psi=np.einsum('ia,abc->ibc',Q.conj().T,final); deta=np.einsum('ia,abc->ibc',Q.conj().T,de2); dphi=np.einsum('ia,abc->ibc',Q.conj().T,dp2)
    prob=np.sum(abs(psi)**2,axis=(1,2)); der=np.stack([2*np.real(np.sum(psi.conj()*D,axis=(1,2))) for D in [deta,dphi]])
    FI=(der/prob)@der.T; ratio=eta0*ell0/V*FI[0,0]+ell0/(4*eta0*V)*FI[1,1]
    assert ratio<=1+1e-12
    V=F(3); pt=F(25,48); pn=F(5,16); pv=1-pt-pn
    A=ell*V*(pt+pn)
    ie=pt*V/(ell*(1+ell*V))+pn*V/(eta*ell)
    ip=pt*4*eta*V*(1+V)/(1+ell*V)
    assert A==1 and pv==F(1,6) and ie==F(125,22) and ip==F(75,11)
    assert eta*ell**2*ie+ell**2/(4*eta)*ip==1
    assert 1/ie+1/ip==F(121,375)
    return {"eta":str(eta),"finite_exact_attainment":{"mean_absorption":str(A),"TMSV_mean_signal":str(V),"TMSV_probability":str(pt),"Fock_probability":str(pn),"vacuum_probability":str(pv),"I_eta":str(ie),"I_phi":str(ip),"weighted_cost":str(1/ie+1/ip)},"phase_approach":rows,"two_query_test":{"tangent_residual":relation,"derivative_norm_residual":normerr,"parallel_gauge_residual":orth,"random_measurement_normalized_trace":float(ratio)}}

def cutoff_certificate():
    N=2; eps=F(1,10); M=F(1); K=[]; ds=[]
    for j in reversed(range(N)):
        d=eps/(N*(1+sum(K))); cap=ceil(2*M/(d*d))-1
        assert 2*M/F(cap+1)<=d*d
        K.insert(0,cap); ds.insert(0,d)
    assert sum(ds)<=eps
    assert sum(ds[j]*sum(K[j+1:]) for j in range(N))<=eps
    return {"N":N,"per_slot_mean_bound":str(M),"eps":str(eps),"cutoffs":K,"distance_bounds":[str(d) for d in ds],"total_distance_upper":str(sum(ds)),"cost_increase_upper":str(sum(ds[j]*sum(K[j+1:]) for j in range(N))),"remark":"Conservative uniform existence bound; not a tractable SDP instance."}

def inverse_certificate():
    # Finite normalized-mode dictionary, 3D lattice encoded as separable amplitude values.
    # These exact rational amplitudes define a passive diagonal channel; NOT a Maxwell scatterer solve.
    grid=[(x,y,z) for x in range(4) for y in range(4) for z in range(4)]
    # 3 complex transmission coefficients, with distinct real amplitudes per coordinate.
    T=[tuple(F(2+q,8) for q in p) for p in grid]
    delta=min(max(abs(a-b) for a,b in zip(T[i],T[j])) for i in range(len(T)) for j in range(i))
    assert delta==F(1,8)
    L=3; r=delta/3; alpha=.01; m=ceil(2/float(r)**2*log(4*L/alpha))
    rng=np.random.default_rng(412); truth=41; t=np.array([float(x) for x in T[truth]])
    # +/- port probabilities |1 +/- t e^{-i phase}|^2 /4; remainder is no selected port.
    counts=[]; obs=[]
    for val in t:
        comp=[]
        for ph in (0,pi/2):
            pp=abs(1+val*np.exp(-1j*ph))**2/4; pm=abs(1-val*np.exp(-1j*ph))**2/4
            n=rng.multinomial(m,[pp,pm,1-pp-pm]); counts.append(n.tolist()); comp.append((int(n[0])-int(n[1]))/m)
        obs.append(complex(*comp))
    D=[max(max(abs(v.real-float(a)),abs(v.imag)) for a,v in zip(tt,obs)) for tt in T]; est=int(np.argmin(D)); assert est==truth
    return {"dictionary_size":len(T),"real_quadrature_separation":str(delta),"coordinate_error_radius":str(r),"trials_per_quadrature":m,"total_trials":2*L*m,"sample_exposure_mean_upper":L*m,"union_failure_upper":4*L*np.exp(-m*float(r)**2/2),"truth":grid[truth],"estimate":grid[est],"counts":counts,"model":"Independent passive normalized channels on synthetic lattice; not arbitrary shape Maxwell validation."}

if __name__=='__main__':
    data={"environment":{"python":sys.version,"numpy":np.__version__,"matplotlib":matplotlib.__version__,"platform":platform.platform()},"joint_FI":tmsv_certificate(),"cutoff":cutoff_certificate(),"scan":scan_certificate(),"finite_dictionary":inverse_certificate()}
    (ROOT/'r06_results.json').write_text(json.dumps(data,indent=2)+'\n')
    for key in ('joint_FI','cutoff','scan','finite_dictionary'):
        d={k:v for k,v in data[key].items() if not k.startswith('exact_')}; print(key,json.dumps(d,indent=2))
    print('PASS R06: exact rational certificates and numerical diagnostics (no external solver)')
