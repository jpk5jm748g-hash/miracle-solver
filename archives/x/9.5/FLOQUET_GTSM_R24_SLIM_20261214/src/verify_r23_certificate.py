"""Reference-complete, state-dependent local hybrid comparison with an arbitrary finite ladder extension.
Analytic inequalities; floating-point evaluation is not an interval certificate.
"""
import verify_r23_pulse as w
from verify_r23 import np,la,old,ROOT,N,g,J,h,T
import json,time

def transform(S,r,ds,dr):
 a=r.reshape(ds,dr,ds,dr).transpose(0,2,1,3).reshape(ds*ds,dr*dr)
 return (S@a).reshape(ds,ds,dr,dr).transpose(0,2,1,3).reshape(ds*dr,ds*dr)

def cert_run(case,periods=20,defer=True,delta=.2):
 tic=time.time();d=3;ids=old.embed_indices(N,d);rho=np.zeros((d**N,d**N),complex);rho[0,0]=1;seq=w.v.fusion(periods,delta,defer);tot=0.;dist=0.;tail=0.;direct4=0.;maxleak=0.;trace_error=0.;count=0
 for gate,ss,phi in seq:
  for s in ss:
   S,_,tau=w.ch(3,gate,phi,case,s);p=old.red(rho,s,N,d)
   if gate in ('X','SWAP'):
    k=len(s);q=3**k;D=5 if k==1 else 4;z=D**k;ind=np.array([sum(int(b)*D**(k-i-1) for i,b in enumerate(np.base_repr(j,base=3).zfill(k))) for j in range(q)]);inds=(ind[:,None]*q+np.arange(q)[None,:]).ravel()
    # Canonical purification; any extension is its image under a channel on reference.
    ev,U=la.eigh((p+p.conj().T)/2);assert min(ev)>-1e-9
    R=(U*np.sqrt(np.maximum(ev,0)))@U.conj().T;vv=R.ravel();pure=np.outer(vv,vv.conj());big=np.zeros((z*q,z*q),complex);big[np.ix_(inds,inds)]=pure
    S4,I4,_=w.ch(D,gate,phi,case,s);rb=transform(S4,big,z,q);rb[np.ix_(inds,inds)]-=transform(S,pure,q,q)
    term=float(sum(abs(la.eigvalsh((rb+rb.conj().T)/2))));pe=np.zeros((z,z),complex);pe[np.ix_(ind,ind)]=p;integ=(I4@pe.ravel()).real;assert integ>-1e-9
    bnd=2*np.sqrt(tau*max(0.,integ));dist+=term;tail+=bnd;count+=1
    if D==4:direct4+=term
    else:
     Sdirect,_,_=w.ch(4,gate,phi,case,s);ii=np.arange(3*q);rr=np.zeros((4*q,4*q),complex);rr[np.ix_(ii,ii)]=pure;rr=transform(Sdirect,rr,4,q);rr[np.ix_(ii,ii)]-=transform(S,pure,q,q);direct4+=float(sum(abs(la.eigvalsh((rr+rr.conj().T)/2))))
   rho=old.apply(rho,S,s,N,d)
  maxleak=max(maxleak,1-np.trace(rho[np.ix_(ids,ids)]).real);trace_error=max(trace_error,abs(np.trace(rho)-1))
 ideal=old.ideal_states(N,delta,periods)[0][-1];over=float(np.trace(rho[np.ix_(ids,ids)]@ideal).real);tot=min(2,max(direct4,dist+tail))
 out=dict(case=case,periods=periods,deferred_endpoint=defer,delta=delta,comparison_count=count,overlap_qutrit=over,hybrid_local_channel_trace_bound=dist,hybrid_extension_tail_trace_bound=tail,direct_four_level_trace_bound=direct4,trace_bound=tot,overlap_lower_numerical_analytic_bound=max(0.,over-tot/2),leakage_upper_numerical_analytic_bound=min(1.,maxleak+tot/2),max_leakage_qutrit=maxleak,trace_error=trace_error,runtime_s=time.time()-tic)
 print('CERT',out,flush=True);return out
if __name__=='__main__':
 out=[];p=ROOT/'results/r23_certificate.json'
 for case,periods,defer in [('nominal',20,True),('stress',20,True),('nominal',4,False),('stress',4,False)]:
  out.append(cert_run(case,periods,defer));p.write_text(json.dumps(out,indent=2))
 print('PASS numerical analytic-bound evaluation',flush=True)
