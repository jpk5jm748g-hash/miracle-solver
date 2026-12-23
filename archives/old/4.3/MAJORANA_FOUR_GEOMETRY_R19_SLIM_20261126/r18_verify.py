#!/usr/bin/env python3
"""R18 uniform source-free cutoff reference, not a calibrated 3D sample."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from fractions import Fraction as F
import json, math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.sparse import eye,kron,diags,csr_matrix
from scipy.sparse.linalg import eigsh,spsolve
A=1465.;alpha=10.;K=.02;beta=20.;gp=.8913;KH=1e-6
I=np.eye(2);X=np.array([[0.,1.],[1.,0.]]);Z=np.diag([1.,-1.]);Y=np.array([[0,-1j],[1j,0]])
tz=np.kron(Z,I);tx=np.kron(X,I);sx=np.kron(I,X);sz=np.kron(I,Z);sy=np.kron(I,Y)
D=np.zeros((8,8));D[4:,4:]=tx;V=np.kron(np.eye(2),tz);T=.25*tz

def midpoint(M):return ((2*np.arange(M)+1-M)/M)*K

def matrices(k,d,v=0.,a=0.):
    if a:xi=4*A/a**2*np.sin(a*k/2)**2;gg=alpha/a*np.sin(a*k)
    else:xi=A*k*k;gg=alpha*k
    H=np.zeros((len(k),8,8));H[:,:4,:4]=(xi+v)[:,None,None]*tz+gg[:,None,None]*(sz@tz)+.3*sx
    H[:,4:,4:]=d*tx-.04*sx+v*tz;H[:,:4,4:]=T;H[:,4:,:4]=T
    return H,xi
E=F(389,10000);parent=F(3,10);hyb=F(1,4);eff=F(7,100);Etail=F(15,100)
assert E+hyb**2*E/(parent*(parent-E))<eff
de=hyb**2*F(34,100)/(F(34,100)**2-F(4,100)**2);ve=F(3,10)-hyb**2*F(4,100)/(F(34,100)**2-F(4,100)**2)
assert Etail+hyb**2*Etail/(parent*(parent-Etail))<1-ve-de
margin=None
for j in range(2000):
    l=F(j,1000);u=F(j+1,1000);yl=F(100,1466)*l*(1-F(100,4*1465)*u);yu=F(100,1465)*u
    lo=l*l+de*de-ve*ve-yu;hi=u*u+de*de-ve*ve-yl
    sq=0 if lo<=0<=hi else min(lo*lo,hi*hi)
    m=sq+4*de*de*yl-2*(u*u+yu+de*de+ve*ve)*eff**2+eff**4
    assert m>0 and l*l+yl+de*de+ve*ve>eff**2
    margin=m if margin is None else min(margin,m)
assert F(100,1465)<=F(1,2) and 1-ve-de>eff
assert ve>de and F(4*1465,100)**2+de*de>ve*ve
# Independently check binary64 eigensolver proposals using explicit products.
worst_orth=0.;worst_eig=0.
def verified_eigh(H):
    global worst_orth,worst_eig
    w,Q=np.linalg.eigh(H)
    assert np.max(abs(w))<2 and np.max(abs(Q))<1.1 and np.max(abs(H))<2
    orth=np.zeros_like(H);hq=np.zeros_like(H)
    for j in range(8):
        orth+=Q[:,j,:,None]*Q[:,j,None,:];hq+=H[:,:,j,None]*Q[:,None,j,:]
    o=float(np.max(abs(orth-np.eye(8))));r=float(np.max(abs(hq-Q*w[:,None,:])))
    assert o<1e-11 and r<1e-11
    worst_orth=max(worst_orth,o);worst_eig=max(worst_eig,r)
    return w,Q

def exp_minus(x):
    y=-x/64;term=np.ones_like(x);z=term.copy()
    for j in range(1,21):term=term*y/j;z=z+term
    for _ in range(6):z=z*z
    return z

def log1p_small(y):
    s=y/(2+y);p=s.copy();out=p.copy()
    for j in range(1,20):p=p*s*s;out=out+p/(2*j+1)
    return 2*out

def tnh(x):
    q=exp_minus(2*abs(x));return np.sign(x)*(1-q)/(1+q)

def certified_energy(d,M):
    H,_=matrices(midpoint(M),d);w,Q=verified_eigh(H)
    L=beta*abs(w)/2+log1p_small(exp_minus(beta*abs(w)))
    return d*d/gp-float(np.mean(np.sum(L,axis=1)))/(2*beta)
M=1024;d0=F(34,100);g=F(8913,10000);kh=F(1,1000000)
C=F(1465)*F(1,50)**4/60+F(10)*F(1,50)**3/24;Drel=10*100*C
assert Drel==F(543,75000)
quad=F(53000)*F(1,50)**2/(6*M*M);roundoff=F(1,10000000);interp=F(13)*F(2,1000)**2/8
nodes=[F(j,500) for j in range(161)]+[F(36,100)+F(j,500) for j in range(43)]+[g/2]
assert nodes[160]==F(32,100) and nodes[161]==F(36,100) and nodes[-1]==g/2
ref=certified_energy(float(d0),M);mins=[]
for d in nodes:
    ed=certified_energy(float(d),M);mins.append((F.from_float(ed)-F.from_float(ref)-Drel*abs(d-d0),d))
node_min,d_min=min(mins);free_margin=node_min-2*(quad+roundoff)-interp-2*kh
assert free_margin>F(3,100000),float(free_margin)
# Uniform positive-branch curvature certificate.
Mh=4096;grid=[F(32,100)+F(j,1000) for j in range(41)];curvs=[]
for d in grid:
    H,_=matrices(midpoint(Mh),float(d));w,Q=verified_eigh(H)
    A1=np.zeros_like(H);Dt=np.zeros_like(H)
    for j in range(8):A1+=D[:,j][None,:,None]*Q[:,None,j,:]
    for j in range(8):Dt+=Q[:,j,:,None]*A1[:,j,None,:]
    th=tnh(beta*w/2);dw=w[:,:,None]-w[:,None,:];diff=th[:,:,None]-th[:,None,:];close=abs(dw)<1e-5
    dd=np.divide(diff,dw,out=np.zeros_like(dw),where=~close);dd=np.where(close,(beta/2)*(1-th[:,:,None]**2),dd)
    curv=2/gp-float(np.mean(np.sum(dd*Dt**2,axis=(1,2))))/4;curvs.append((F.from_float(curv),d))
curv_min,curv_d=min(curvs);Lip=F(400,3)
curv_quad=Lip*138*F(1,50)/(2*Mh);curv_dgrid=Lip*2*F(1,2000);curv_lattice=Lip*2*100*C;curv_hartree=Lip*3*2*kh;curv_round=F(3,1000)
curv_lower=curv_min-curv_quad-curv_dgrid-curv_lattice-curv_hartree-curv_round
assert curv_lower>F(3,10),float(curv_lower)
protected=E-F(2,100)-2*kh;assert protected==F(9449,500000)
Cgrad=(10+225*kh)*C;Cd=Cgrad/F(3,10);Cv=kh*(15*C+15*Cd);Cg=F(37,293000)+Cd+Cv
print('global energy margin',float(free_margin),'curvature floor',float(curv_lower),'protected gap',float(protected),flush=True)
# Independent numerical solutions of the same regularized model.
def fields(d,a,k):
    def ff(v):
        H,xi=matrices(k,d,v,a);w,Q=np.linalg.eigh(H);tan=np.tanh(beta*w/2)
        n=2-.25*np.mean(np.einsum('mij,mj,mij->m',Q,tan,V@Q));pg=-.25*np.mean(np.einsum('mij,mj,mij->m',Q,tan,D@Q))
        om=-np.mean(np.sum(np.logaddexp(beta*w/2,-beta*w/2),axis=1))/(2*beta)+np.mean(xi)+2*v
        return n,pg,om
    v=brentq(lambda v:v-KH*(ff(v)[0]-2),-2*KH,2*KH,xtol=1e-15);n,pg,om=ff(v)
    return v,2*d/gp+pg,d*d/gp-v*v/(2*KH)-2*v+om
rows=[];k=midpoint(2048)
for a in [10.,5.,2.5,1.25,0.]:
    d=brentq(lambda d:fields(d,a,k)[1],.32,.36,xtol=1e-13);v,r,f=fields(d,a,k)
    xx=np.linspace(0,2,12001);y=100*xx/A*(1-a*a*xx/(4*A));B=np.zeros((len(xx),8,8));B[:,:4,:4]=(xx+v)[:,None,None]*tz+np.sqrt(y)[:,None,None]*(sz@tz)+.3*sx;B[:,4:,4:]=d*tx-.04*sx+v*tz;B[:,:4,4:]=T;B[:,4:,:4]=T
    gap=float(np.min(abs(np.linalg.eigvalsh(B))));rows.append(dict(a_nm=a,d_meV=d,v_meV=v,z=0.,residual_pair=abs(r),gap_meV_sampled=gap,free_energy_meV=f))
print('branch:',rows,flush=True)
# Hard-wall truncation with the same bulk fields; finite end fields are frozen.
a=10.;d=rows[0]['d_meV'];v=rows[0]['v_meV'];N=400;t=A/a**2;so=alpha/(2*a);B=-t*tz-1j*so*(sy@tz)
U=csr_matrix(np.block([[(2*t+v)*tz+.3*sx,T],[T,d*tx-.04*sx+v*tz]]));J=csr_matrix(np.block([[B,np.zeros((4,4))],[np.zeros((4,8))]]));sh=diags(np.ones(N-1),1,format='csr')
H=kron(eye(N),U)+kron(sh,J)+kron(sh.T,J.getH());vals,Q=eigsh(H,k=8,sigma=1e-7,which='LM',tol=1e-10,v0=np.random.default_rng(51).normal(size=8*N));ix=np.argsort(abs(vals));vals=vals[ix];Q=Q[:,ix]
res=float(np.linalg.norm(H@Q-Q*vals,axis=0).max());assert res<1e-7
P0=Q[:,:2];density=np.sum(abs(P0.reshape(N,8,2))**2,axis=(1,2))/2
C4=np.kron(Y,Y);C8=np.block([[C4,np.zeros((4,4))],[np.zeros((4,4)),C4]])
qpos=P0[:,np.argmax(vals[:2])];qc=(qpos.conj().reshape(N,8)@C8.T).reshape(-1)
uv=np.column_stack([(qpos+qc)/np.sqrt(2),-1j*(qpos-qc)/np.sqrt(2)]);S=(uv.conj().T@uv).real;sw,su=np.linalg.eigh(S);uv=uv@su@np.diag(1/np.sqrt(sw))@su.T
pos=np.repeat(np.linspace(0,1,N),8);xp=(uv.conj().T@(pos[:,None]*uv)).real;_,rot=np.linalg.eigh(xp);uv=uv@rot
assert np.linalg.norm(uv.conj().T@uv-np.eye(2))<1e-8
phs=float(np.linalg.norm((uv.conj().reshape(N,8,2).transpose(0,2,1)@C8.T).transpose(0,2,1).reshape(8*N,2)-uv));assert phs<1e-8
patch=int(1200/a);wl=float(np.sum(abs(uv[:8*patch,0])**2));wr=float(np.sum(abs(uv[-8*patch:,1])**2));Ec=.01;eps=max(math.sqrt(max(0,2-2*math.sqrt(w))) for w in (wl,wr));link_error=2*Ec*eps
W=np.zeros((8*N,8),complex)
for j,node in enumerate([0,N-1]):
    for sp in range(2):W[8*node+sp,2*j+sp]=math.sqrt(.02);W[8*node+2+sp,4+2*j+sp]=math.sqrt(.02)
Ws=csr_matrix(W);WW=Ws@Ws.getH();G=spsolve(-H+1j*WW,W);sc=np.eye(8)-2j*W.conj().T@G;un=float(np.linalg.norm(sc.conj().T@sc-np.eye(8)));assert un<1e-7
GLL=2-np.linalg.norm(sc[:2,:2],'fro')**2+np.linalg.norm(sc[4:6,:2],'fro')**2
out=dict(scope='source-free uniform cutoff reference only; synthetic KH, London stiffness and pairing coupling; no device calibration',rational_effective_gap_margin=float(margin),improved_full_gap_meV=str(E),tail_gap_meV=str(Etail),energy_certificate=dict(nodes=len(nodes),midpoint_M=M,node_min_meV=float(node_min),node_min_d=float(d_min),quadrature_per_energy_meV=float(quad),roundoff_per_energy_meV=float(roundoff),interpolation_meV=float(interp),hartree_meV=float(2*kh),all_spacing_relative_gradient_per_meV=float(Drel),margin_meV=float(free_margin),all_minimizers_abs_d_meV=[.32,.36]),curvature_certificate=dict(midpoint_M=Mh,nodes=len(grid),sample_min=float(curv_min),at_d=float(curv_d),k_quad=float(curv_quad),d_grid=float(curv_dgrid),lattice=float(curv_lattice),hartree=float(curv_hartree),rounding=float(curv_round),lower=float(curv_lower)),verified_eigensolver_max_entry_orth=worst_orth,verified_eigensolver_max_entry_residual=worst_eig,protected_gap_meV=float(protected),pair_convergence_constant=float(Cd),hartree_convergence_constant=float(Cv),gap_convergence_constant=float(Cg),branch=rows,finite_wire=dict(N=N,a_nm=a,E1_meV=float(abs(vals[0])),E2_meV=float(abs(vals[2])),eigen_residual=res,phs_mode_residual=phs,edge_L_200nm=float(sum(density[:20])),edge_R_200nm=float(sum(density[-20:])),GLL_e2h=float(GLL),scattering_unitary_residual=un,patch_nm=1200,patch_left_weight=wl,patch_right_weight=wr,illustrative_coupler_meV=Ec,patch_link_norm_error_numerical=link_error))
(Path(__file__).resolve().parent/'r18_results.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS R18',json.dumps(out,indent=2))
