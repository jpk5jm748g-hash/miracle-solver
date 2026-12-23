"""R23 upper bound on Davies decay rates, inverse-size spectral floor, and spectral-slope ETH certificate.
All matrix grouping and root/slope estimates are floating point, not exact degeneracy certification.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from verify_r22_theory import np,la,groups,matrices,symbasis,ROOT,GAMMA,J,g,h,j,TOL
import json, math

def spectral(N,beta):
 H,T,fs=matrices(N);E,V,k,er,tr=symbasis(H,T,N);d=len(E);delta=E[:,None]-E[None,:];K=(k[:,None]-k[None,:])%N
 f0=[V.conj().T@f@V for f in fs];Q=sum((f*np.exp(beta*delta/4))@(f*np.exp(-beta*delta/4)) for f in f0)
 U=V.copy()
 for eg in groups(E):
  for mom in set(k[eg]):
   ids=eg[k[eg]==mom];_,W=la.eigh(Q[np.ix_(ids,ids)]);U[:,ids]=V[:,ids]@W
 f=[U.conj().T@x@U for x in fs];Q=sum((x*np.exp(beta*delta/4))@(x*np.exp(-beta*delta/4)) for x in f);qq=np.diag(Q).real
 # actual modular multiplier constant at finite N (analytic volume uniform C_beta is much more conservative)
 C=max(la.norm(F*np.exp(beta*delta/4),2) for F in f[:2]);ratecap=4*GAMMA*C*C*N
 p=np.exp(-beta*(E-E[0]));p/=p.sum();A=(f[1]-np.dot(p,np.diag(f[1]))*np.eye(d))*np.sqrt(np.sqrt(p[:,None]*p[None,:]));rates=[];weights=[];freqs=[]
 for group in groups(delta.ravel()):
  a0,b0=np.unravel_index(group,(d,d));mu=delta[a0[0],b0[0]]
  for mom in set(K[a0,b0]):
   a,b=a0[K[a0,b0]==mom],b0[K[a0,b0]==mom];D=GAMMA*(np.diag((qq[a]+qq[b])/2)-N*sum(F[np.ix_(a,a)]*F[np.ix_(b,b)].T for F in f[:2]));D=(D+D.conj().T)/2
   l,R=la.eigh(D);w=abs(R.conj().T@A[a,b])**2;good=l>1e-9;assert min(l)>-1e-8 and w[~good].sum()<1e-8
   rates.extend(l[good]);weights.extend(w[good]);freqs.extend([mu]*sum(good))
 l,w,mu=map(np.array,[rates,weights,freqs]);W=w.sum();m2=w@(mu*mu);I=w@(1/l);S0=w@(2*l/(l*l+mu*mu));gap=min(l);lower=2*W/(ratecap+m2/(gap*W));assert max(l)<=ratecap+1e-8 and I>=W/ratecap-1e-9 and S0>=lower-1e-9
 # Rescaled probability law Fourier transform exact: Cauchy mixture characteristic function.
 t=1.7;char=np.sum(w*np.exp(-l*t/N+1j*mu*t/N))/W;centered=w@np.exp(-l*t/N)/W;bound=t*np.sqrt(m2/W)/N;assert abs(char-centered)<=bound+1e-10
 return dict(N=N,beta=beta,C_modular_finite=float(C),gap_numeric=float(gap),rate_max=float(max(l)),rate_cap=float(ratecap),W=float(W),M2=float(m2),I=float(I),I_lower=float(W/ratecap),S0=float(S0),S0_lower=float(lower),rescaled_characteristic_difference=float(abs(char-centered)),rescaled_characteristic_bound=float(bound))

def slope(N,beta=.4):
 H,T,fs=matrices(N);E,V,k,er,tr=symbasis(H,T,N);p=np.exp(-beta*(E-E.min()));p/=p.sum();e0=p@E;A=sum(fs[::2])/N;B=sum(fs[1::2])/N
 mean=np.array([p@np.diag(V.conj().T@F@V).real for F in (A,B)]);err=0.;bound=0.;maxy=0.;cnt=0;worst_direct=0.;worst_upper=0.;min_gap=1e10
 for mom in sorted(set(k)):
  ii=np.where(k==mom)[0];U=V[:,ii];e=E[ii];order=np.argsort(e);U=U[:,order];e=e[order];GG=groups(e);F=[U.conj().T@O@U for O in (A,B)];Y=1j*(fs[0]@fs[1]) # XZ=-iY, so iXZ=Y
  maxy=max(maxy,float(np.max([la.norm((U.conj().T@Y@U)[np.ix_(b,b)],2) for b in GG])))
  for bb in GG:
   if abs(e[bb[0]]-e0)>1:continue
   cnt+=len(bb);EE=e[bb[0]];other=np.setdiff1d(np.arange(len(e)),bb);gap=min(abs(e[other]-EE)) if len(other) else 1e10;min_gap=min(min_gap,gap);s=min(1e-4,gap/10);r=s/(gap-3*s) if len(other) else 0.
   # Ordered perturbed eigenvalues alone recover eigenvalues of each compressed directional average with certified analytic remainder.
   zmax=0.
   for theta in np.arange(16)*2*np.pi/16:
    c=np.array([np.cos(theta),np.sin(theta)]);C=c[0]*F[0]+c[1]*F[1];v=la.eigvalsh(np.diag(e)+s*C)[bb];num=(v-EE)/s;exact=la.eigvalsh(C[np.ix_(bb,bb)]);er=float(max(abs(num-exact)));assert er<=r+5e-7;err=max(err,er);bound=max(bound,r);zmax=max(zmax,float(max(abs(num-c@mean)))+r)
   worst_upper=max(worst_upper,zmax/np.cos(np.pi/16));z=np.array([np.diag(f[np.ix_(bb,bb)]).real for f in F]).T-mean;worst_direct=max(worst_direct,float(np.max(np.linalg.norm(z,axis=1))))
 assert worst_direct<=worst_upper+1e-7 and maxy<1e-8
 return dict(N=N,beta=beta,shell_states=cnt,min_gap_numeric=float(min_gap),max_slope_error=err,max_analytic_remainder=bound,max_Y_compression=maxy,worst_state_basis_lower=worst_direct,finite_difference_direction_net_upper=worst_upper)

if __name__=='__main__':
 out={'status':'finite-volume diagnostics with numerical frequency grouping','spectral':[],'ETH':[]};p=ROOT/'results/r23_theory.json'
 for N in [4,6,8]:
  for b in [0.,.4,1.]:
   r=spectral(N,b);out['spectral'].append(r);print('SPEC',r,flush=True);p.write_text(json.dumps(out,indent=2))
 for N in [4,6,8,10]:
  r=slope(N);out['ETH'].append(r);print('ETH',r,flush=True);p.write_text(json.dumps(out,indent=2))
 print('PASS',flush=True)
