#!/usr/bin/env python3
"""Reproducible illustrative calculations; not interval-certified or device measurements."""
from pathlib import Path
import json, csv
import numpy as np
from scipy.constants import h, hbar, k, c, sigma, elementary_charge as e
from scipy.special import roots_legendre
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent

def nodes(n,a,b):
    x,w=roots_legendre(n); return a+(x+1)*(b-a)/2,w*(b-a)/2

def nB(x): return 1/np.expm1(x)
def quantum(Th,Tc): return np.pi**2*k*k*(Th*Th-Tc*Tc)/(6*h)
def eps(w):
    return 6.7*(1+(1.827e14**2-1.495e14**2)/(1.495e14**2-w*w-1j*0.9e12*w))

def planar(d,Th,Tc,N,X=32,Y=24):
    # Two identical local semi-infinite polar dielectrics separated by vacuum.
    # Split around the narrow Reststrahlen band and surface-mode pole.
    scale=hbar/(k*Th); ws=np.sqrt((6.7*1.827e14**2+1.495e14**2)/7.7)
    cuts=sorted(set([0., X]+[float(w*scale) for w in np.r_[np.linspace(1.45e14,1.90e14,31),ws+0.9e12*np.array([-8,-4,-2,-1,0,1,2,4,8])] if 0<w*scale<X]))
    parts=[nodes(max(12,N//24),a,b) for a,b in zip(cuts[:-1],cuts[1:])]
    x=np.concatenate([v[0] for v in parts]); wx=np.concatenate([v[1] for v in parts]); q,wq=nodes(max(64,N//3),0,1); y,wy=nodes(N,0,Y)
    omega=x*k*Th/hbar; k0=omega/c; ep=eps(omega)[:,None]
    # propagating: q = kz/k0. evanescent: y = kappa*d.
    kz=k0[:,None]*q; kz2=k0[:,None]*np.sqrt(ep-1+q*q+0j)
    kze=1j*y[None,:]/d; kze2=np.sqrt((ep-1)*k0[:,None]**2+kze*kze+0j)
    prop=[]; ev=[]; mx=0.; mn=1.
    for p in (False,True):
        a=ep if p else 1.
        r=(a*kz-kz2)/(a*kz+kz2)
        re=(a*kze-kze2)/(a*kze+kze2)
        tp=(1-abs(r)**2)**2/abs(1-r*r*np.exp(2j*kz*d))**2
        te=4*re.imag**2*np.exp(-2*y)/abs(1-re*re*np.exp(-2*y))**2
        mx=max(mx,float(tp.max()),float(te.max())); mn=min(mn,float(tp.min()),float(te.min()))
        prop.append(k0*k0*(tp@(wq*q))/(2*np.pi))
        ev.append((te@(wy*y))/(2*np.pi*d*d))
    th=hbar*omega*(nB(x)-nB(x*Th/Tc)); weight=wx*th*k*Th/(2*np.pi*hbar)
    out=np.array([np.dot(weight,v) for v in prop+ev]); assert mx<=1+1e-10 and mn>=-1e-10
    return out,mx

def tpv(Th,Tc,Elo,Ehi,K,N=256):
    # Ideal two-polarization hard-k cutoff, tau=1 in finite energy band only.
    E,w=nodes(N,Elo*e,Ehi*e); W=w/(h)*K*K/(2*np.pi)
    nh=nB(E/(k*Th)); etaC=1-Tc/Th
    def eval_(mu):
        nc=nB((E-mu)/(k*Tc)); j=nh-nc; jp=-nc*(1+nc)/(k*Tc)
        F=np.dot(W,j); Q=np.dot(W,E*j); P=mu*F
        S=k*np.dot(W,j*((E-mu)/(k*Tc)-E/(k*Th)))
        return P,Q,S,F+mu*np.dot(W,jp),F
    mu=brentq(lambda u:eval_(u*e)[3],0,etaC*Ehi,xtol=1e-14)*e
    P,Q,S,_,F=eval_(mu)
    assert S>=0 and np.isclose(P+Tc*S,etaC*Q,rtol=1e-12)
    assert P/Q<=etaC+1e-12
    return dict(mu_eV=mu/e,P_W_m2=P,Q_W_m2=Q,eta=P/Q,exergy_eff=P/(etaC*Q),entropy_W_m2K=S,photon_flux_m2s=F,eta_C=etaC)

def algebra():
    rng=np.random.default_rng(2911); worst=0.; unit=0.; reciprocity=0.
    for _ in range(100):
        X=rng.normal(size=(7,7)); H=(X+X.T)/2
        W=rng.normal(size=(7,9)); G=np.linalg.inv(H+0.5j*W@W.T)
        S=np.eye(9)-1j*W.T@G@W
        unit=max(unit,np.linalg.norm(S.conj().T@S-np.eye(9),2))
        t=S[4:,:4]; worst=max(worst,np.linalg.svd(t,compute_uv=False)[0]**2)
        reciprocity=max(reciprocity,abs(np.linalg.norm(t,'fro')**2-np.linalg.norm(S[:4,4:],'fro')**2))
    assert unit<1e-10 and worst<=1+1e-10 and reciprocity<1e-10
    return dict(max_unitarity_residual=unit,max_transmission_eigenvalue=worst,max_reciprocity_residual=reciprocity)

def main():
    Th,Tc=400.,300.; bb=sigma*(Th**4-Tc**4); gaps=[10,30,100,300,1000]; rows=[]
    for gap in gaps:
        d=gap*1e-9
        a,_=planar(d,Th,Tc,240); b,mx=planar(d,Th,Tc,480); z,_=planar(d,Th,Tc,720,36,28)
        rows.append(dict(gap_nm=gap,prop_s=z[0],prop_p=z[1],evan_s=z[2],evan_p=z[3],total=z.sum(),blackbody_ratio=z.sum()/bb,refinement_rel_240_480=abs(a.sum()-b.sum())/z.sum(),refinement_rel_480_720=abs(z.sum()-b.sum())/z.sum(),max_sample_tau=mx))
    with (ROOT/'planar.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    q=quantum(Th,Tc); bounds=[dict(K_m_inv=K,flux_W_m2=K*K/(2*np.pi)*q) for K in (1e7,1e8,1e9)]
    pv=tpv(1000.,300.,.30,.35,1e7); pv2=tpv(1000.,300.,.30,.35,1e7,512)
    pv['refinement_rel_power']=abs(pv2['P_W_m2']-pv['P_W_m2'])/pv2['P_W_m2']
    result=dict(Th_K=Th,Tc_K=Tc,blackbody_W_m2=bb,single_channel_W=q,conductance_300K_W_K=np.pi**2*k*k*300/(3*h),cutoff_bounds=bounds,tpv=pv,algebra=algebra(),numerical_status='floating-point quadrature, not interval-certified; toy model, not measured')
    (ROOT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    fig,ax=plt.subplots(figsize=(6.4,3.6)); ax.loglog(gaps,[r['total'] for r in rows],'o-',label='Total');ax.loglog(gaps,[r['evan_p'] for r in rows],'s--',label='Evanescent p');ax.axhline(bb,ls=':',label='Far-field blackbody');ax.set(xlabel='Vacuum gap (nm)',ylabel='Net flux (W m$^{-2}$)');ax.grid(True,which='both',alpha=.25);ax.legend();fig.tight_layout();fig.savefig(ROOT/'planar.png',dpi=240);plt.close(fig)
    print(json.dumps(result,indent=2));print(rows)
if __name__=='__main__':main()
