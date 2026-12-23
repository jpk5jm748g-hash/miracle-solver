#!/usr/bin/env python3
"""R10 reproducible ordinary floating-point diagnostics (not interval proofs).
Geometry, exact finite-c Bethe integrals, sequential Gaussian readout, and shock laws.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[k]='1'
from pathlib import Path
from itertools import permutations
import json, csv, platform, math
import numpy as np
import scipy
from scipy.optimize import root
from scipy.special import roots_legendre, roots_hermite, erfc
from scipy.linalg import eigh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]; O=R/'results'; F=R/'figures'; O.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
rng=np.random.default_rng(20261214)
def savecsv(name,rows):
    with open(O/name,'w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# Use the actual R05 antisymmetrized amplitude on exactly elastic shells.
perms=[(p,(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))) for p in permutations(range(3))]
def amp(p,q,sigma=.8):
    out=0.
    for s,sign in perms:
        ds=(q-p[...,list(s)])**2
        out+=sign*sum(np.exp(-sigma**2*(ds[...,i]+ds[...,j])/2) for i,j in [(0,1),(0,2),(1,2)])
    return 2*np.pi*sigma*sigma*out
# Dense-support-hole construction. l=-1.5, b=0.2. Test a full parameter box.
# This samples geometry, not a proof about arbitrary measurable sets.
rows=[]; l=-1.5; b=.2; D=b-l
for delta in [.12,.06,.03,.015,.0075,.00375]:
    n=2000; x=l+rng.uniform(0,1,n)*delta**2/D
    a=b-2*delta+rng.uniform(-1,1,n)*delta**2/(100*D)
    c=b+2*delta+rng.uniform(-1,1,n)*delta**2/(100*D)
    s=rng.uniform(.25,.5,n); y=b+s*delta
    su=x+a+c-y; dis=2*(x*x+a*a+c*c-y*y)-su*su
    assert np.min(dis)>0
    z1=(su-np.sqrt(dis))/2; z3=(su+np.sqrt(dis))/2
    p=np.stack([x,a,c],1); q=np.stack([z1,y,z3],1)
    mom=float(np.max(abs(p.sum(1)-q.sum(1)))); eng=float(np.max(abs((p*p).sum(1)-(q*q).sum(1))))
    scaled=(z1-x)*D/delta**2; appr=-(4-s*s)
    der=(z1-y)/(z3-z1)
    assert z1.max()<l and (abs(z3-b)<delta).all() and (abs(der)>.5).all() and (abs(der)<2).all()
    rows.append(dict(delta=delta,samples=n,momentum_residual=mom,energy_residual=eng,scaled_inward_error=float(max(abs(scaled-appr))),min_outside_margin=float(min(l-z1)),min_partner_jacobian=float(min(abs(der))),max_partner_jacobian=float(max(abs(der)))))
assert max(z['energy_residual'] for z in rows)<1e-12 and rows[-1]['scaled_inward_error']<rows[0]['scaled_inward_error']
savecsv('r10_dense_hole.csv',rows)
# A bounded essential support with an open hole: exact double-root branch then split.
open_rows=[]
for l,a,c in [(-2,-1,1),(-3,-.2,.15),(0,1,3),(-5,-4,-3.99)]:
    z=(l+a+c+np.sqrt(l*l+a*a+c*c-l*a-l*c-a*c))/3
    q1=l+a+c-2*z
    assert a<z<c and q1<l
    p=np.array([l,a,c]); q=np.array([q1,z,z]); axis=np.ones(3)/np.sqrt(3)
    for theta in [1e-4,1e-5,1e-6,1e-7]:
        qq=q*np.cos(theta)+np.cross(axis,q)*np.sin(theta)+axis*(axis@q)*(1-np.cos(theta))
        if qq[0]<l and a<qq[1]<c and a<qq[2]<c and qq[1]!=qq[2]: break
    assert qq[0]<l and np.all((qq[1:]>a)&(qq[1:]<c))
    assert abs(sum(qq)-sum(p))<1e-11 and abs(qq@qq-p@p)<1e-10
    open_rows.append(dict(l=l,a=a,c=c,split_angle=theta,q1=float(qq[0]),q2=float(qq[1]),q3=float(qq[2]),amplitude=float(amp(p,qq))))
savecsv('r10_open_gap.csv',open_rows)
# Finite-c actual resonant Bethe pair: evaluate the Gaussian potential directly and via Fourier cutoff.
L=2*np.pi; c=1.; sigma=.6; I=np.array([-2,-1,3.])
fun=lambda k:L*k+2*np.arctan((k[:,None]-k[None,:])/c).sum(1)-2*np.pi*I
sol=root(fun,I,tol=1e-12); k=sol.x; root_res=float(np.max(abs(fun(k)))); assert root_res<1e-11
ks=[k,-k[::-1]]
def coeff(k):
    out=[]
    for p,_ in perms:
        A=1+0j
        for j in range(3):
            for m in range(j+1,3):
                if p[j]>p[m]:
                    u=k[p[m]]-k[p[j]]; A*=(u-1j*c)/(u+1j*c)
        out.append(A)
    return out
z,w=roots_legendre(20); u=((np.arange(10)[:,None]+(z+1)/2)/10).ravel(); w=np.tile(w/20,10)
U,V=np.meshgrid(u,u,indexing='ij'); a=L*U; b=L*(1-U)*V; W=6*L**3*(1-U)**2*(1-V)*w[:,None]*w[None,:]
def wave(k):
    out=np.zeros(a.shape,complex)
    for (p,_),A in zip(perms,coeff(k)):
        out+=A*np.exp(1j*(-k[p[0]]*a+k[p[2]]*b))
    return out
A,B=map(wave,ks); weight=W*B.conj()*A/np.sqrt(np.sum(W*abs(A)**2)*np.sum(W*abs(B)**2))
positions=np.stack([np.zeros_like(a),a,a+b],axis=-1)
def gx(x): return sum(np.exp(-.5*((x+j*L)/sigma)**2) for j in range(-4,5))
def pot_from_g(g):
    ga,gb,gab=g(a),g(b),g(a+b);return ga*gb+ga*gab+gb*gab
ref=np.sum(weight*pot_from_g(gx)); rows_f=[]; gauss_c=np.sqrt(2*np.pi)*sigma/L; ag=.5*sigma**2*(2*np.pi/L)**2
G=gauss_c*(1+2*np.exp(-ag*np.arange(1,100)**2).sum())
for K in [1,2,3,4,6,8,10]:
    def gk(x):
        return gauss_c*(1+2*sum(np.exp(-ag*m*m)*np.cos(m*x*2*np.pi/L) for m in range(1,K+1)))
    v=pot_from_g(gk); value=np.sum(weight*v)
    # Independent density-mode inclusion-exclusion identity on random positions.
    X=rng.uniform(0,L,(40,3)); den=lambda m:np.exp(2j*np.pi*m*X/L).sum(-1)
    vden=np.zeros(len(X),complex)
    for m in range(-K,K+1):
        for n in range(-K,K+1):
            bracket=den(m+n)*den(-m)*den(-n)-den(n)*den(-n)-den(m)*den(-m)-den(m+n)*den(-m-n)+6
            vden+=.5*gauss_c**2*np.exp(-ag*(m*m+n*n))*bracket
    gd1=gk(X[:,0]-X[:,1]);gd2=gk(X[:,1]-X[:,2]);gd3=gk(X[:,0]-X[:,2]); identity=float(max(abs(vden-(gd1*gd2+gd1*gd3+gd2*gd3))))
    tail=gauss_c*np.sqrt(np.pi/ag)*erfc(np.sqrt(ag)*K)
    # G <= g_K(0)+tail; ||V-V_K|| <= N(N-1)(N-2) G tail.
    Gupper=gauss_c*(1+2*np.exp(-ag*np.arange(1,K+1)**2).sum())+tail
    bound=6*Gupper*tail
    err=float(abs(value-ref)); assert identity<1e-11 and err<=bound+1e-12
    rows_f.append(dict(K=K,matrix_abs=float(abs(value)),matrix_error=err,analytic_cutoff_bound=float(bound),density_identity_error=identity))
assert abs(abs(ref)-.145710597)<1e-6
savecsv('r10_bethe_density_modes.csv',rows_f)
# Cyclic one-particle regulator with exact Weyl phase relation for T=0,pi.
# Quasifree determinant evaluates two-observation characteristic functions, using
# independent Gaussian integration of the first measurement's random phase.
def det_char(G,V): return np.linalg.det(np.eye(len(G))+G[:,None]*(V-np.eye(len(G))))
node,wt=roots_hermite(24); sr=np.array([.7,-.5]); meas=[]
for K in [8,16,32,64]:
    eps=1/K; d=4*K; n=np.arange(-2*K,2*K); S=np.roll(np.eye(d),1,axis=0); D0=(S+S.T)/2
    phase=np.exp(-1j*np.pi*eps*n*n); D1=phase.conj()[:,None]*D0*phase[None,:]
    vals,U=eigh(D0); vals1,U1=eigh(D1)
    def exp0(t):return (U*np.exp(1j*t*np.sqrt(eps)*vals))@U.conj().T
    def exp1(t):return (U1*np.exp(1j*t*np.sqrt(eps)*vals1))@U1.conj().T
    occ=.6*np.exp(-.8*(eps*n)**2); delta=eps**(1/3); B=exp1(sr[1]); ordered=det_char(occ,exp0(sr[0])@B)
    z=0j
    for x,w in zip(node,wt):
        xi=x/(np.sqrt(2)*delta)
        z+=w*det_char(occ,exp0(sr[0]/2-xi)@B@exp0(sr[0]/2+xi))
    sequential=z/np.sqrt(np.pi)*np.exp(-.5*delta**2*(sr@sr))
    com=float(np.linalg.norm(D0@D1-D1@D0,2)); analytic_com=2*np.pi*eps
    # Use actual one-particle commutator norm in the many-body comparison.
    char_bound=.5*delta**2*float(sr@sr)+abs(sr[1])*(1/(np.sqrt(2*np.pi)*delta)+abs(sr[0])/2)*eps*float(occ.sum())*com
    assert com<=analytic_com+1e-12 and abs(sequential-ordered)<=char_bound+1e-12
    # Exact two-time outcome increment variance from random phase formula.
    mean2=0.
    for x,w in zip(node,wt):
        kick=exp0(x/(np.sqrt(2)*delta)); D=np.sqrt(eps)*(kick.conj().T@D1@kick-D0)
        diag=np.diag(D); mu=np.dot(occ,diag).real
        variance=np.sum((occ[:,None]*(1-occ[None,:]))*abs(D)**2).real
        mean2+=w*(variance+mu*mu)
    inc=2*delta**2+mean2/np.sqrt(np.pi)
    direct=np.sqrt(eps)*(D1-D0); inc0=float(np.sum(occ[:,None]*(1-occ[None,:])*abs(direct)**2).real+np.dot(occ,np.diag(direct)).real**2)
    N2=occ.sum()**2+(occ*(1-occ)).sum(); inc_bound=2*delta**2+2*inc0+2*eps**2*N2*com**2/(4*delta**2)
    assert inc<=inc_bound+1e-11
    meas.append(dict(K=K,epsilon=eps,dimension=d,delta=delta,mean_N=float(occ.sum()),commutator=com,commutator_bound=analytic_com,characteristic_error=float(abs(sequential-ordered)),characteristic_bound=float(char_bound),ordered_real=float(ordered.real),sequential_real=float(sequential.real),increment_second_moment=float(inc),increment_bound=float(inc_bound)))
savecsv('r10_sequential.csv',meas)
# Shock Hugoniot check, physical mass convention U=2P/M, pressure p=4e.
sh=[]
for r in [1.001,1.01,1.05,1.2,1.5,1.8,1.95]:
    m1=1.; m2=r; t1=1/m1;t2=1/m2;p1=1.;p2=(2*r-1)/(2-r); j=np.sqrt((p2-p1)/(t1-t2));s=0.; U1=j*t1;U2=j*t2;E1=p1/4+m1*U1**2/4;E2=p2/4+m2*U2**2/4
    flux=lambda M,U,E:np.array([M*U,2*E,U*(3*E-M*U*U/2)])
    residual=float(np.max(abs(flux(m1,U1,E1)-flux(m2,U2,E2))))
    diff=p2-r**3; exact=(r-1)**3*(r+1)/(2-r); assert abs(diff-exact)<1e-12 and residual<1e-10 and diff>0
    sh.append(dict(compression=r,pressure_ratio=p2,isentrope_ratio=r**3,pressure_excess=diff,rankine_hugoniot_residual=residual))
savecsv('r10_shocks.csv',sh)
# Plot real computations. No curve is claimed to certify the continuum theorem.
fig,ax=plt.subplots(figsize=(5.9,3.25));ax.loglog([x['delta'] for x in rows],[x['scaled_inward_error'] for x in rows],'o-',label='Max scaled expansion error');ax.set(xlabel='Hole chart scale',ylabel='Absolute error');ax.grid(True,which='both',alpha=.25);ax.legend();fig.tight_layout();fig.savefig(F/'r10_hole.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(5.9,3.25));ax.semilogy([x['K'] for x in rows_f],[max(x['matrix_error'],1e-17) for x in rows_f],'o-',label='Matrix element difference');ax.semilogy([x['K'] for x in rows_f],[x['analytic_cutoff_bound'] for x in rows_f],'--',label='Analytic norm bound');ax.set(xlabel='Fourier cutoff index',ylabel='Absolute error / bound');ax.grid(True,which='both',alpha=.25);ax.legend();fig.tight_layout();fig.savefig(F/'r10_formfactor.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(5.9,3.25));ax.loglog([x['epsilon'] for x in meas],[x['characteristic_error'] for x in meas],'o-',label='Sequential versus ordered');ax.loglog([x['epsilon'] for x in meas],[x['characteristic_bound'] for x in meas],'--',label='Comparison bound');ax.set(xlabel='Semiclassical parameter',ylabel='Characteristic-function difference');ax.grid(True,which='both',alpha=.25);ax.legend();fig.tight_layout();fig.savefig(F/'r10_measure.pdf');plt.close(fig)
result=dict(status='PASS',environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__),seed=20261214,dense_hole=rows,open_gap=open_rows,bethe=dict(c=c,L=L,sigma=sigma,I=I.tolist(),roots=k.tolist(),root_residual=root_res,direct_matrix_real=float(ref.real),direct_matrix_imag=float(ref.imag),direct_matrix_abs=float(abs(ref)),rows=rows_f),sequential=meas,shocks=sh,scope='Floating-point geometry, finite-volume finite-c quadrature, cyclic free regulator determinant and equilibrium shock diagnostics; no interval or full continuum simulation certificate.')
(O/'verification_r10.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2)); print('ALL R10 ASSERTIONS PASSED')
