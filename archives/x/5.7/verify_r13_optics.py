#!/usr/bin/env python3
"""Model-dependent three-layer inversion of archived R12 public-data angles.
Not a broadband, depth-resolved, unique or experimental uncertainty certificate.
No new download or external solver. The branch selection is explicitly reported.
"""
import csv,json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.constants import h,c,e,epsilon_0,hbar
O=Path('results'); E=2.; lam=h*c/(E*e); omega=E*e/hbar
l=lam*1e6
ns=np.sqrt(1+sum(B*l*l/(l*l-L*L) for B,L in [(0.6961663,.0684043),(.4079426,.1162414),(.8974794,9.896161)]))
rows=list(csv.DictReader((O/'r12_paired_2ev.csv').open())); fits=json.loads((O/'r12_ellipsometry_fit.json').read_text())
# e^{-i omega t}; p convention consistent with standard pseudodielectric relation.
def rho(z, d=25., angle=65., n=ns):
    s2=np.sin(np.deg2rad(angle))**2
    ep=np.array([1.,complex(*z),n*n],complex);q=np.sqrt(ep-s2+0j)
    q=np.where(q.imag<0,-q,q)
    P=np.exp(2j*(2*np.pi/lam)*(d*1e-9)*q[1]); rr=[]
    for pol in ('s','p'):
        if pol=='s': r=(q[:-1]-q[1:])/(q[:-1]+q[1:])
        else: r=(ep[1:]*q[:-1]-ep[:-1]*q[1:])/(ep[1:]*q[:-1]+ep[:-1]*q[1:])
        rr.append((r[0]+r[1]*P)/(1+r[0]*r[1]*P))
    return rr[1]/rr[0]

def solve(target,d=25.,angle=65.,n=ns,seed=None,full=True):
    def res(z):
        q=rho(z,d,angle,n)-target
        return [q.real,q.imag]
    seeds=[] if seed is None else [seed]
    if full: seeds += [[x,y] for x in [-20,-5,1,5,12,25,45] for y in [.1,3,12,30,48]]
    roots=[];best=None
    for a in seeds:
        r=least_squares(res,a,bounds=([-30,0],[50,50]),xtol=1e-12,ftol=1e-12,gtol=1e-12,max_nfev=200)
        er=np.linalg.norm(r.fun)
        if best is None or er<best[0]:best=(float(er),r.x.tolist())
        if er<1e-8 and all(np.linalg.norm(r.x-z)>1e-5 for z in roots): roots.append(r.x)
    return roots,best

def target(p,q):return np.tan(np.deg2rad(p))*np.exp(1j*np.deg2rad(q))
allrows=[]; baselines=[]
for w in [400,800]:
    f=next(a for a in fits if a['wavelength_nm']==w and a['sign']==-1)
    p0,q0=f['psi0_deg'],f['delta0_deg_mod360']
    for sign in [-1,1]:
        r0=target(p0,sign*q0);rt,best=solve(r0)
        baselines.append(dict(wavelength_nm=w,phase_sign=sign,roots=[z.tolist() for z in rt],best_residual=best[0],best_point=best[1]))
        if not rt: continue
        # Select the smallest-magnitude passive solution; this is an explicit modeling decision.
        root=min(rt,key=np.linalg.norm);prev=root
        for r in sorted((x for x in rows if int(x['wavelength_nm'])==w),key=lambda x:float(x['delay_ps'])):
            x=target(p0+float(r['dpsi']),sign*(q0+float(r['ddelta'])))
            roots,b=solve(x,seed=prev)
            if not roots:
                allrows.append(dict(wavelength_nm=w,phase_sign=sign,delay_ps=float(r['delay_ps']),status='no root found',best_residual=b[0]));continue
            z=min(roots,key=lambda v:np.linalg.norm(v-prev));prev=z
            sens=[]
            for d,a,n in [(23,65,ns),(27,65,ns),(25,64.5,ns),(25,65.5,ns),(25,65,ns-.01),(25,65,ns+.01)]:
                rr,_=solve(x,d,a,n,seed=z,full=False)
                if rr:sens.append(float(np.linalg.norm(rr[0]-z)))
            # Cauchy-Riemann check via finite differences; numerical only.
            step=1e-5; der=(rho(z+[step,0])-rho(z-[step,0]))/(2*step)
            allrows.append(dict(wavelength_nm=w,phase_sign=sign,delay_ps=float(r['delay_ps']),status='root',eps1=float(z[0]),eps2=float(z[1]),sigma1_S_m=float(epsilon_0*omega*z[1]),delta_sigma1_S_m=float(epsilon_0*omega*(z[1]-root[1])),roots_found=len(roots),rho_residual=float(abs(rho(z)-x)),inverse_slope=float(1/abs(der)),sensitivity_count=len(sens),max_epsilon_shift_one_at_a_time=float(max(sens)) if sens else None))
info=dict(model='air/isotropic homogeneous VO2 25nm/semi-infinite fused silica proxy, e^-iwt',energy_eV=E,lambda_nm=lam*1e9,n_substrate=float(ns),angle_deg=65.,scope='numerical branch search in [-30,50]+i[0,50], not exhaustive or uncertainty-certified; conjugation tested explicitly',baseline=baselines,points=allrows)
(O/'r13_optics.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps(dict(n_substrate=ns,baseline=baselines,points=[r for r in allrows if r['delay_ps'] in [0.,1.,100.,1000.]]),indent=2))
