"""Reproduction of the successful public PR 193 run 47051047422.
Standalone extraction of the executed workflow; formatting/comments differ.
Pin Python 3.11, pyscf==2.8.0 numpy==1.26.4 scipy==1.13.1 h5py==3.11.0.
"""
import numpy as np,json,pyscf,platform,scipy
from pyscf import gto,scf,lib
from pyscf.x2c import x2c
from scipy.linalg import block_diag
atoms=['C','Br','Cl','F','H']
xyz=np.array([[-.5726,.4481,.4097],[1.1957,-.1834,-.0279],[-1.8109,-.6845,-.0687],[-.7774,1.6418,-.2001],[-.6318,.5898,1.4868]])
def molecule(coords):return gto.M(atom=list(zip(atoms,coords)),unit='Angstrom',basis='def2-svp',charge=0,spin=0,verbose=0)
def orth(s):
 e,u=np.linalg.eigh(s);return (u/np.sqrt(e))@u.T
def norm(x):return float(np.linalg.norm(x,2))
optical=[]
for sign in (1,-1):
 q=xyz*np.array([sign,1,1]);mol=molecule(q)
 rhf=scf.RHF(mol).x2c();rhf.conv_tol=1e-10;rhf.kernel();assert rhf.converged
 mf=scf.GHF(mol).x2c();mf.conv_tol=1e-12;mf.conv_tol_grad=1e-8;mf.max_cycle=150
 dm=block_diag(rhf.make_rdm1()/2,rhf.make_rdm1()/2);mf.kernel(dm0=dm);assert mf.converged
 S=mf.get_ovlp();F=mf.get_fock(dm=mf.make_rdm1());e,C=mf.eig(F,S)
 res=norm(F@C-S@C*e);ortherr=norm(C.conj().T@S@C-np.eye(len(e)))
 with mol.with_common_orig((0,0,0)):
  xm=mf.with_x2c.get_xmol()[0];r=np.array([block_diag(v,v) for v in xm.intor_symmetric('int1e_r',comp=3)])
  prp=xm.intor('int1e_sprsp',comp=12,hermi=0).reshape(3,4,xm.nao_nr(),xm.nao_nr());prp=np.array([x2c._sigma_dot(v*(.5/lib.param.LIGHT_SPEED)**2) for v in prp])
  d=mf.with_x2c.picture_change((r,prp));bare=np.array([block_diag(v,v) for v in mol.intor_symmetric('int1e_r',comp=3)])
 occ=C[:,mf.mo_occ>0];vir=C[:,mf.mo_occ==0];D=np.array([vir.conj().T@a@occ for a in d]);B=np.array([vir.conj().T@a@occ for a in bare]);gaps=e[mf.mo_occ==0,None]-e[None,mf.mo_occ>0]
 strength=2/3*gaps*np.sum(abs(D)**2,axis=0);bare_strength=2/3*gaps*np.sum(abs(B)**2,axis=0)
 row=dict(mirror=sign,ghf_x2c_total=float(mf.e_tot),scalar_rhf_total=float(rhf.e_tot),fock_residual=res,overlap_residual=ortherr,occupied=int(occ.shape[1]),virtual=int(vir.shape[1]),frontier_gap=float(np.min(gaps)),pc_dipole_hermiticity=max(norm(a-a.conj().T) for a in d),independent_particle_strength_sum=float(strength.sum()),bare_strength_sum=float(bare_strength.sum()),frontier_pair_strength=float(strength[:2,-2:].sum()),frontier_pair_bare_strength=float(bare_strength[:2,-2:].sum()))
 print('OPT_JSON='+json.dumps(row),flush=True);optical.append(row)
 assert res<1e-7 and ortherr<1e-8 and row['pc_dipole_hermiticity']<1e-8
assert abs(optical[0]['ghf_x2c_total']-optical[1]['ghf_x2c_total'])<1e-7
assert abs(optical[0]['independent_particle_strength_sum']-optical[1]['independent_particle_strength_sum'])<1e-6
base=molecule(xyz);ref=scf.RHF(base).x2c();ref.conv_tol=1e-10;ref.kernel();assert ref.converged
L=orth(ref.get_ovlp());n=base.nao_nr();J=block_diag(L,L);b=ref.mo_coeff[:,32:36];V=block_diag(b,b)
direction=(xyz[1]-xyz[0]);direction/=np.linalg.norm(direction);rows=[]
for step in (.01,.005,.0025):
 H=[];E=[]
 for sgn in (-1,1):
  q=xyz.copy();q[1]+=sgn*step*direction;mol=molecule(q);mf=scf.RHF(mol).x2c();mf.conv_tol=1e-10;mf.kernel();assert mf.converged
  Lq=orth(mf.get_ovlp());overlap=L@gto.intor_cross('int1e_ovlp',base,mol)@Lq;u,sv,vh=np.linalg.svd(overlap);U=u@vh
  h=scf.GHF(mol).x2c().get_hcore();Z=block_diag(Lq,Lq);U2=block_diag(U,U);h=U2@Z@h@Z@U2.T;F=U@Lq@mf.get_fock()@Lq@U.T
  baseV=np.linalg.solve(J,V);scalar=(h[:n,:n]+h[n:,n:])/2;h=block_diag(F,F)+h-block_diag(scalar,scalar)
  H.append(baseV.conj().T@h@baseV);E.append(float(mf.e_tot))
 deriv=(H[1]-H[0])/(2*step);row=dict(step_angstrom=step,energy_derivative_Ha_per_A=(E[1]-E[0])/(2*step),directional_curvature_Ha_per_A2=(E[0]+E[1]-2*ref.e_tot)/step**2,frontier_derivative_norm_Ha_per_A=norm(deriv),frontier_derivative_real=deriv.real.tolist(),frontier_derivative_imag=deriv.imag.tolist(),min_cross_overlap_singular=float(sv.min()));print('DERIV_JSON='+json.dumps(row),flush=True);rows.append(row)
print('SUMMARY_JSON='+json.dumps(dict(pyscf=pyscf.__version__,numpy=np.__version__,scipy=scipy.__version__,python=platform.python_version(),geometry='public NIST CHFClBr',model='one-electron X2C GHF, independent particle electric dipole picture change; aligned scalar Fock plus core SOC derivative',rows=len(rows))),flush=True)
