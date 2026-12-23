#!/usr/bin/env python3
"""Snapshot-enriched common electronic frame; check BO curvature against V2."""
from nonadiabatic import *

def main():
 p=np.loadtxt(D/'ecg_basis.csv',delimiter=',',skiprows=1);Rs=np.linspace(.7,3.5,71);A,b=params(p,R0);sr,hr,_=raw(p,p,R0);v,U=la.eigh((sr+sr.T)/2);keep=v>1e-10;X=U[:,keep]/np.sqrt(v[keep]);A=A[:,None];b=b[:,None];C,d=params(p,R0);C=C[None,:];d=d[None,:];H=[]
 for R in Rs:
  h=0.
  for swap in [False,True]:
   c=C[...,::-1,::-1] if swap else C;z=d[...,::-1] if swap else d
   for s in [1,-1]:h=h+prim(A,b,c,s*z,R)[1]/4
  a=X.T@h@X;H.append((a+a.T)/2)
 H=np.array(H);ev,vec=la.eigh(H[17],subset_by_index=[0,11]);cols=[vec];snaps=np.arange(0,len(Rs),5)
 for j in snaps:cols.append(la.eigh(H[j],subset_by_index=[0,2])[1])
 Q,s,_=la.svd(np.concatenate(cols,axis=1),full_matrices=False);r=int(np.sum(s>1e-6));Q=Q[:,:r];G=Q.T@H@Q;print('snapshot rank',r,'min retained',s[r-1],flush=True);np.savez_compressed(D/'snapshot_frame.npz',R=Rs,H=G);out=[]
 for k,N in [(min(20,r),240),(r,240),(r,480),(r,720)]:
  a=solve(Rs,G,N,k);assert a['variational_check'];out.append(a);print(a,flush=True)
 (D/'nonad_refine_results.json').write_text(json.dumps(dict(snapshot_rank=r,runs=out),indent=2))
if __name__=='__main__':main()
