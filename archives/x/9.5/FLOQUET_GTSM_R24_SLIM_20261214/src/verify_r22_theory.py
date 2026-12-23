"""R22 resolvent certificate and worst-state moment diagnostics. Numerical gap grouping only."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy.linalg as la, scipy.sparse as sp, json, math
from pathlib import Path
from verify_r20 import matrices,symbasis,groups,J,g,h,j,GAMMA,TOL
ROOT=Path(__file__).resolve().parent.parent

def spectral(N,beta=.4):
 H,T,fs=matrices(N);E,V,k,er,tr=symbasis(H,T,N);d=len(E);delta=E[:,None]-E[None,:];K=(k[:,None]-k[None,:])%N
 f0=[V.conj().T@f@V for f in fs];Q=sum((f*np.exp(beta*delta/4))@(f*np.exp(-beta*delta/4)) for f in f0)
 W=V.copy()
 for eg in groups(E):
  for mom in set(k[eg]):
   ids=eg[k[eg]==mom];_,U=la.eigh(Q[np.ix_(ids,ids)]);W[:,ids]=V[:,ids]@U
 f=[W.conj().T@x@W for x in fs];Q=sum((x*np.exp(beta*delta/4))@(x*np.exp(-beta*delta/4)) for x in f);qq=np.diag(Q).real
 p=np.exp(-beta*(E-E[0]));p/=p.sum();A=f[1]-np.dot(p,np.diag(f[1]))*np.eye(d);A=A*np.sqrt(np.sqrt(p[:,None]*p[None,:]));
 rates=[];weights=[];freqs=[];zero_weight=0;res=0.
 for group in groups(delta.ravel()):
  a0,b0=np.unravel_index(group,(d,d));mu=delta[a0[0],b0[0]]
  for mom in set(K[a0,b0]):
   sel=K[a0,b0]==mom;a,b=a0[sel],b0[sel]
   C=GAMMA*(np.diag((qq[a]+qq[b])/2)-N*sum(x[np.ix_(a,a)]*x[np.ix_(b,b)].T for x in f[:2]));C=(C+C.conj().T)/2
   l,U=la.eigh(C);y=U.conj().T@A[a,b];w=abs(y)**2;good=l>1e-9;zero_weight+=w[~good].sum();assert min(l)>-1e-8
   rates.extend(l[good]);weights.extend(w[good]);freqs.extend([mu]*sum(good))
   if any(good):
    bb=U[:,good]@(y[good]/l[good]);res=max(res,np.linalg.norm(C@bb-A[a,b]))
 l,w,mu=map(np.array,[rates,weights,freqs]);I=np.sum(w/l);S0=np.sum(2*w*l/(l*l+mu*mu));kap=min(l);M2=np.sum(w*mu*mu);bound=S0/2+np.sqrt(S0*S0/4+2*S0*M2/kap**3)
 assert 2*I<=bound+1e-9 and zero_weight<1e-9 and M2<=(2*j)**2+1e-9
 grid=np.linspace(-30,30,601);spe=np.array([np.sum(2*w*l/(l*l+(v-mu)**2)) for v in grid]);assert spe.max()<=2*I+1e-9
 out=dict(N=N,beta=beta,resolvent=float(I),S0=float(S0),spectrum_grid_max=float(spe.max()),upper_2I=float(2*I),reverse_upper=float(bound),finite_gap_numeric=float(kap),M2=float(M2),weight=float(w.sum()),identity_weight=float(zero_weight),residual=float(res));print('SPEC',out,flush=True);return out

def eth(N,beta=.4):
 d=2**N;bits=np.arange(d);z=np.array([1-2*((bits>>i)&1) for i in range(N)]);Z=sp.diags(z.mean(axis=0));X=sum((sp.csr_matrix((np.ones(d),(bits^(1<<i),bits)),shape=(d,d)) for i in range(N)),sp.csr_matrix((d,d)))/N
 # Y=(0,-i;i,0), Y|0>=i|1>, Y|1>=-i|0>
 Y=sum((sp.csr_matrix((1j*z[i],(bits^(1<<i),bits)),shape=(d,d)) for i in range(N)),sp.csr_matrix((d,d),dtype=complex))/N
 H=sp.diags(-J*np.sum(z*np.roll(z,-1,axis=0),axis=0)-h*z.sum(axis=0))-g*N*X
 # translation orbit basis, independent of full dense diagonalization
 seen=set();orbs=[];rot=lambda b:((b<<1)&(d-1))|(b>>(N-1))
 for a in range(d):
  if a in seen:continue
  o=[a];b=rot(a)
  while b!=a:o.append(b);b=rot(b)
  seen.update(o);orbs.append(o)
 sec=[]
 for k in range(N):
  row=[];col=[];val=[];i=0
  for o in orbs:
   n=len(o)
   if k*n%N:continue
   row.extend(o);col.extend([i]*n);val.extend(np.exp(-2j*np.pi*k*np.arange(n)/N)/np.sqrt(n));i+=1
  U=sp.csr_matrix((val,(row,col)),shape=(d,i));Hs=(U.conj().T@H@U).toarray();E,V=la.eigh(Hs);ops=[]
  for A in [X,Y,Z]:ops.append(V.conj().T@(U.conj().T@A@U).toarray()@V)
  sec.append((E,ops))
 allE=np.concatenate([x[0] for x in sec]);emin=allE.min();probs=np.exp(-beta*(allE-emin));pZ=probs.sum();e0=allE@probs/pZ;mean=sum((np.array([np.diag(o).real for o in ops])@np.exp(-beta*(E-emin))/pZ for E,ops in sec),np.zeros(3));lower=0;upper=0;count=0;maxdim=0;moment8=0;moment64=0
 for E,ops in sec:
  for eg in groups(E):
   if abs(E[eg[0]]-e0)>1:continue
   count+=len(eg);maxdim=max(maxdim,len(eg));ys=[o[np.ix_(eg,eg)]-mean[i]*np.eye(len(eg)) for i,o in enumerate(ops)];norms=np.array([np.max(abs(la.eigvalsh(y))) for y in ys]);upper=max(upper,np.linalg.norm(norms));lower=max(lower,np.max(np.linalg.norm(np.array([np.diag(y).real for y in ys]),axis=0)));moment8+=np.sum(abs(la.eigvalsh(ys[2]))**8);moment64+=np.sum(abs(la.eigvalsh(ys[2]))**64)
 assert lower<=upper+1e-10 and len(allE)==d
 out=dict(N=N,beta=beta,shell_states=count,largest_joint_dim_diagnostic=maxdim,lower=float(lower),upper=float(upper),Z_moment8_upper=float(moment8**(1/8)),Z_moment64_upper=float(moment64**(1/64)),mean_energy_density=float(e0/N));print('ETH',out,flush=True);return out

if __name__=='__main__':
 out={'status':'finite-size floating-point diagnostics; no asymptotic proof','spectral':[],'ETH':[]};p=ROOT/'results/r22_theory.json'
 for N in [4,6,8]:out['spectral'].append(spectral(N));p.write_text(json.dumps(out,indent=2))
 for N in [4,6,8,10,12]:out['ETH'].append(eth(N));p.write_text(json.dumps(out,indent=2))
 print('PASS',flush=True)
