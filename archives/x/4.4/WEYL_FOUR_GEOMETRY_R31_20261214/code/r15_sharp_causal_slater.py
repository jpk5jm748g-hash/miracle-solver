#!/usr/bin/env python3
"""Reproduce the R15 finite-time hyperbolic propagation / Slater cutoff certificates.

Theorems are proved in paper.tex.  All tests use the *unchanged* two-orbital
Weyl hopping, arbitrary Peierls phases, and site-scalar Gaussian onsite noise.
Time dependence: two unequal segments with distinct flux and onsite potentials.
Units: a=t=hbar=e=1.  No random-data fit enters a theorem constant.
"""
import math, json, csv
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import eigvalsh
from scipy.sparse.linalg import expm_multiply
from scipy.special import gammainc

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'; FIG=ROOT/'figures'; DATA.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
rng=np.random.default_rng(15012026)
sx=np.array([[0,1],[1,0]],complex)
sy=np.array([[0,-1j],[1j,0]],complex)
sz=np.diag([1.,-1.]).astype(complex)
Tx=(sz-1j*sx)/2; Ty=(sz-1j*sy)/2; Tz=sz/2
Tmap=(Tx,Ty,Tz)
assert max(abs(np.linalg.norm(Tmap[j],2)-[1,1,.5][j]) for j in range(3))<1e-13

def ball(R):
    return sorted((x,y,z) for x in range(-R,R+1) for y in range(-R,R+1)
                  for z in range(-R,R+1) if abs(x)+abs(y)+abs(z)<=R)

def build(sites,potential,flux,phase_shift=0.0):
    ids={p:i for i,p in enumerate(sites)}
    H=sparse.lil_matrix((2*len(sites),2*len(sites)),dtype=complex)
    J=sparse.lil_matrix(H.shape,dtype=complex)
    for p,i in ids.items():
        H[2*i:2*i+2,2*i:2*i+2]=-2*sz+potential[p]*np.eye(2)
        for j in range(3):
            n=tuple(p[q]+int(q==j) for q in range(3))
            if n not in ids: continue
            k=ids[n]
            ph=np.exp(1j*(flux*p[0] if j==1 else (phase_shift if j==2 else 0)))
            h=Tmap[j]*ph
            H[2*i:2*i+2,2*k:2*k+2]=h
            H[2*k:2*k+2,2*i:2*i+2]=h.conj().T
            if j==2:
                J[2*i:2*i+2,2*k:2*k+2]=1j*h
                J[2*k:2*k+2,2*i:2*i+2]=-1j*h.conj().T
    return H.tocsr(),J.tocsr()

def crossing_weights(S,Omega):
    S=set(S); O=set(Omega); vals=[]
    for p in S:
        for axis in range(3):
            for sign in (-1,1):
                n=tuple(p[k]+(sign if k==axis else 0) for k in range(3))
                if n in O and n not in S:
                    vals.append((p,n,1.0 if axis<2 else .5))
    return vals

def phi(d,a):
    return math.exp(a)*float(gammainc(d,a)) if d>0 else math.exp(a)

def refined(R,T,k):
    if k<=0: return 5*T
    v=5*T*math.sinh(k)
    return math.exp(-k*R)*math.expm1(v)/math.sinh(k)

def propagate(H1,H2,init,T):
    first=expm_multiply((-1j*(T*.45))*H1,init)
    return expm_multiply((-1j*(T*.55))*H2,first)

# Hermitian logarithmic-norm certificate tested independently of time-propagation
lognorm=[]
for flux,sigma,kvec in [(0,0,(.2,.4,.6)),(.71,3,(.55,.31,1.1)),(math.pi/2,30,(1.,1.,.3)),(1.2,80,(0.0,0.0,1.4))]:
    sites=ball(1)
    pot={p:float(sigma*rng.normal()) for p in sites}
    H,_=build(sites,pot,flux)
    H=H.toarray()
    w=np.array([math.exp(sum(kvec[j]*p[j] for j in range(3))) for p in sites for _ in range(2)])
    A=(-1j)*(w[:,None]/w[None,:])*H
    Herm=(A+A.conj().T)/2
    eigen=float(eigvalsh(Herm)[-1])
    bound=2*math.sinh(kvec[0])+2*math.sinh(kvec[1])+math.sinh(kvec[2])
    assert eigen<=bound+1e-12
    lognorm.append({'flux':flux,'sigma':sigma,'kappa':list(kvec),'actual_log_norm':eigen,'certified_log_norm':bound,'pass':True})

records=[]
for R in (2,3):
    inside=ball(R); outer=ball(R+1)
    ids={p:i for i,p in enumerate(outer)}; subids={p:i for i,p in enumerate(inside)}
    origin=(0,0,0); index=ids[origin]; sidx=subids[origin]
    cross=crossing_weights(inside,outer)
    summ=sum(w for p,n,w in cross)
    # R14 bound at the same T, row weight 5 (outside lattice sum over all outgoing bonds)
    for flux,sigma,T in [(0.,0.,.14),(math.pi/2,2.,.14),(.7,25.,.14),(math.pi/2,80.,.07)]:
        p1={p:float(sigma*rng.normal()) for p in outer}
        p2={p:p1[p]+0.3*(p[0]-p[2]) for p in outer}
        Hbig1,Jbig1=build(outer,p1,flux)
        Hbig2,Jbig2=build(outer,p2,flux+.19,phase_shift=.15)
        Hsmall1,_=build(inside,p1,flux)
        Hsmall2,_=build(inside,p2,flux+.19,phase_shift=.15)
        # Fixed choices; each gives a mathematically valid upper bound without optimizer assumptions
        k=2.12 if R==2 and T>.1 else (2.43 if R==3 and T>.1 else (2.7 if R==2 else 3.11))
        new=refined(R,T,k)
        old=(summ/5)*phi(R+1,5*T)
        ee=[];ex=[];norm_u=[];errors=[];current_diff=0.;zprob=0.
        for chi,weight in enumerate((1.0,0.5)):
            v0=np.zeros(2*len(outer),complex);v0[2*index+chi]=1.
            s0=np.zeros(2*len(inside),complex);s0[2*sidx+chi]=1.
            ue=propagate(Hbig1,Hbig2,v0,T)
            us=propagate(Hsmall1,Hsmall2,s0,T)
            embed=np.zeros_like(ue)
            for p,j in subids.items():embed[2*ids[p]:2*ids[p]+2]=us[2*j:2*j+2]
            eps=float(np.linalg.norm(ue-embed));errors.append(eps)
            assert eps<=new+1e-9 and eps<=old+1e-9,(R,flux,sigma,eps,new,old)
            # Slater trace difference upper bound: 2n epsilon for initial mixed gamma
            inner=np.vdot(ue,embed)
            pure_trace=2*math.sqrt(max(0,1-abs(inner)**2))
            norm_u.append(float(abs(np.linalg.norm(ue)-1)))
            ee.append(pure_trace)
            current_diff +=weight*float(np.vdot(ue,Jbig2@ue).real-np.vdot(embed,Jbig2@embed).real)
            # exact axial Chernoff one-sided/two-sided tail for L=2
            L=2;kax=1.9
            zp=sum(float(np.vdot(ue[2*i:2*i+2],ue[2*i:2*i+2]).real) for i,p in enumerate(outer) if abs(p[2])>=L)
            zprob=max(zprob,zp)
            axial_bound=min(1.,2*math.exp(-2*kax*L+2*T*math.sinh(kax)))
            assert zp<=axial_bound+1e-12,(zp,axial_bound)
        total_trace=sum(w*tr for w,tr in zip((1.,.5),ee))
        assert total_trace<=2*1.5*new+1e-9
        assert abs(current_diff)<=2*1.5*new+1e-9
        records.append({'R':R,'flux':float(flux),'sigma':sigma,'T':T,'chosen_kappa':k,
            'actual_state_error_max':max(errors),'old_r14_certificate':old,'new_r15_certificate':new,
            'certificate_improvement_factor':old/new,'trace_distance_actual_upper':total_trace,
            'trace_distance_certificate':3*new,'current_difference_actual':current_diff,
            'current_difference_certificate':3*new,'axial_tail_actual_max':zprob,
            'axial_tail_chernoff_certificate':axial_bound,'max_unitarity_defect':max(norm_u),'pass':True})

out={'source':'unchanged two-orbital R1-R14 Weyl nearest-neighbor hopping; two-segment driven onsite and Peierls phases',
     'units':'t=hbar=a=e=1','rng_seed':15012026,
     'logarithmic_norm_cases':lognorm,'finite_cutoff_cases':records,
     'all_pass':True}
(DATA/'r15_verification.json').write_text(json.dumps(out,indent=2,allow_nan=False))
with open(DATA/'r15_boundary_certificates.csv','w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=records[0].keys());wr.writeheader();wr.writerows(records)
print('R15 PASS:',len(lognorm),'independent logarithmic-norm certificates;',len(records),'two-segment truncated-dynamics / Slater certificates')
for r in records:
    print('R=',r['R'],'flux=',round(r['flux'],3),'sigma=',r['sigma'],'T=',r['T'],
      'actual=',f"{r['actual_state_error_max']:.9g}",'R14=',f"{r['old_r14_certificate']:.6g}",
      'R15=',f"{r['new_r15_certificate']:.6g}",'factor=',f"{r['certificate_improvement_factor']:.3g}")

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
x=np.arange(len(records))
fig,ax=plt.subplots(figsize=(7.4,3.5))
ax.semilogy(x,[r['actual_state_error_max'] for r in records], 's-',label='Exact propagated-state error')
ax.semilogy(x,[r['old_r14_certificate'] for r in records], 'o--',label='R14 Poisson certificate')
ax.semilogy(x,[r['new_r15_certificate'] for r in records], 'd-',label='R15 hyperbolic certificate')
ax.set_xticks(x,[f"R={r['R']}\nσ={r['sigma']:g}, β={r['flux']:.2g}" for r in records],fontsize=7)
ax.set_ylabel('State-vector norm / certified bound')
ax.set_title('R15: external-disorder-independent truncation certificates')
ax.legend(fontsize=8); ax.grid(alpha=.25)
fig.tight_layout();fig.savefig(FIG/'r15_sharp_cutoff_and_slater.png',dpi=180);plt.close(fig)
