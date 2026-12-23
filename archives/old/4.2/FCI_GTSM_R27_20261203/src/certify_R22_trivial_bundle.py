#!/usr/bin/env python3
"""Exact global frame test for the finite rank-six two-twist bundle.
Reference and trial frames are floating proposals only; integer inequalities
certify injectivity of the projected constant frame on every continuous box.
"""
from certify_R22_flux_surface import *
from diagnose_R22_chern import frame,X,Y
# Fixed periodic seam-gauge reference, proposed by averaging sample projectors.
refpath=ROOT/'results/R22_reference.npz'
if refpath.exists():
 data=np.load(refpath);Rr,Ri=data['real'],data['imag']
else:
 Ff=[frame(2*np.pi*i/12,2*np.pi*j/12)[0] for i,j in it.product(range(12),repeat=2)]
 avg=sum(v@v.conj().T for v in Ff)/len(Ff);_,R=eigh(avg,subset_by_index=(D-6,D-1))
 Rr=np.rint(R.real*S).astype(np.int64);Ri=np.rint(R.imag*S).astype(np.int64)
 np.savez_compressed(refpath,real=Rr,imag=Ri)
assert Rr.shape==Ri.shape==(D,6)

def gram(qr,qi):
 assert int((qr*qr+qi*qi).sum(0).max())<2*S*S and 4*S*S<2**53
 return (qr.T@qr+qi.T@qi,qr.T@qi-qi.T@qr)
def gramdef(qr,qi):
 r,i=gram(qr,qi);return F(bound(r-np.eye(r.shape[0],dtype=np.int64)*S*S,i),S*S)
gref=gramdef(Rr,Ri);assert gref<F(1,1000)
# Reflections in seam gauge are signed permutations, K optional. All diagonal
# seam signs transform as dictated by bond orientation; inversion adds sigma_z.
# To transfer reference injectivity from quadrant, compare R and transformed R.
def transform(reflect_y=False,anti=False):
 p=[];sg=[]
 for s in st:
  js=[j for j in range(18) if s>>j&1]
  ks=[2*(3*(2-j//6 if reflect_y else j//6)+(2-(j//2)%3))+j%2 for j in js]
  p.append(ix[sum(1<<j for j in ks)])
  sg.append((-1)**(sum(ks[i]>ks[j] for i in range(3) for j in range(i+1,3))+(sum(j%2 for j in js) if reflect_y else 0)))
 T=np.array(sg)[:,None];pr=np.empty_like(Rr);pi=np.empty_like(Ri)
 pr[p]=T*Rr;pi[p]=T*Ri*(-1 if anti else 1);return pr,pi

def cross(ar,ai,br,bi):return ar.T@br+ai.T@bi,ar.T@bi-ai.T@br

def refdist(pr,pi):
 cr,ci=cross(Rr,Ri,pr,pi)
 # Compute I-RR* on transformed reference using arbitrary-precision integers.
 r=pr.astype(object)*S*S-(Rr.astype(object)@cr.astype(object)-Ri.astype(object)@ci.astype(object))
 i=pi.astype(object)*S*S-(Rr.astype(object)@ci.astype(object)+Ri.astype(object)@cr.astype(object))
 res=F(bound(r,i),S**3)
 return 2*(res+F(101,100)*gref)
dref=[refdist(*transform(False,True)),refdist(*transform(True,False))]
assert max(dref)<F(1,500),dref
# A composition of both reflections is at most their sum away in projector norm.
sym_loss=2*sum(dref)
print('reference Gram/symmetry errors',float(gref),list(map(float,dref)),flush=True)
# All determinant coordinate phases are rational at a rational tangent.
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def powers(t):
 z=unit(t);z=(z[0],-z[1]);p=[(F(1),F(0))]
 for _ in range(6):p.append(mul(p[-1],z))
 return p

def seam_q(qr,qi,t,u):
 a,b=powers(t),powers(u); ph={(x,y):mul(a[x],b[y]) for x,y in set(zip(X,Y))}
 pr=np.array([int(ph[x,y][0]*S) for x,y in zip(X,Y)],dtype=np.int64)[:,None]
 pi=np.array([int(ph[x,y][1]*S) for x,y in zip(X,Y)],dtype=np.int64)[:,None]
 z=qr*pr-qi*pi;w=qr*pi+qi*pr
 return np.sign(z)*(np.abs(z)//S),np.sign(w)*(np.abs(w)//S)
# Full-Fock norm of the phase-rounding error of the Hamiltonian.
herr=sum(F(int(np.asarray((abs(A)+abs(B)).sum(1)).max()),2*S) for A,B in parts)
# Direct positive definiteness using exact rational elimination on 12x12 realification.
def positive_definite(a):
 a=[[int(x) for x in row] for row in a];n=len(a);p=1
 for k in range(n):
  pivot=a[k][k]
  if pivot<=0:return False
  for i in range(k+1,n):
   for j in range(k+1,n):
    v=a[i][j]*pivot-a[i][k]*a[k][j];assert v%p==0;a[i][j]=v//p
  p=pivot
 return True

def overlap_lower(qr,qi):
 cr,ci=cross(qr,qi,Rr,Ri)
 # C=(cr+i ci)/S^2. Exact 6x6 Gram of C using Python integers.
 fr,fi=cr.astype(object),ci.astype(object)
 gr=fr.T@fr+fi.T@fi;gi=fr.T@fi-fi.T@fr
 d=np.linalg.svd((cr+1j*ci)/S**2,compute_uv=False)[-1]
 a=max(0,int(d*1000)-2);assert a>0
 G=1000000*np.block([[gr,-gi],[gi,gr]])-a*a*S**4*np.eye(12,dtype=object)
 assert positive_definite(G)
 return F(a,1000)

# Use the exact block ranks at origin (same through globally isolated family).
# The numerical proposal may have internal degeneracies, but its full residual
# to the known rank-six separated subspace is certified without internal gaps.
def frame_certificate(t,u,E7lo):
 cs=np.array([int(c*S) for c in [F(1),*unit(t),*unit(u)]],dtype=np.int64)
 cand=[]
 for b,(kx,ky,ar,ai,_) in enumerate(blocks):
  H=np.tensordot(cs.astype(float)/S,ar+1j*ai,axes=1)/S
  e,v=eigh(H,subset_by_index=(0,5),driver='evr',check_finite=False)
  cand.extend((e[j],b,v[:,j]) for j in range(6))
 cand.sort(key=lambda x:x[0]);cand=cand[:6]
 Q=np.column_stack([bases[b]@v for e,b,v in cand]);er=np.rint(np.array([e for e,b,v in cand])*S).astype(np.int64)
 qr=np.rint(Q.real*S).astype(np.int64);qi=np.rint(Q.imag*S).astype(np.int64)
 g=gramdef(qr,qi);assert g<F(1,1000)
 A=sum((c*A for c,(A,B) in zip(cs,parts)),start=parts[0][0]*0);B=sum((c*B for c,(A,B) in zip(cs,parts)),start=parts[0][1]*0)
 row=int(np.asarray((abs(A)+abs(B)).sum(1)).max());assert (row+2*int(np.abs(er).max()))*S<2**61
 dr=A@qr-B@qi-2*qr*er[None,:];di=A@qi+B@qr-2*qi*er[None,:]
 res=F(bound(dr,di),2*S*S)+F(101,100)*herr
 sep=E7lo-F(int(er.max()),S);assert sep>0
 leakage=3*res/sep
 sr,si=seam_q(qr,qi,t,u)
 sv=overlap_lower(sr,si)
 # <=sqrt(2*816*6)/S + sqrt(2)/S * ||Q||_F < 1/5000.
 lower=(sv/F(101,100)-leakage-F(1,5000))/F(101,100)
 return lower,dict(gram=str(g),residual=str(res),separation=str(sep),overlap=str(sv),leakage=str(leakage))

def run(max_tests=14000):
 data=json.loads((ROOT/'results/R22_surface.json').read_text());assert data['status']=='PASS'
 stack=[(list(map(F,a['box'])),F(a['E6_upper']),F(a['E7_lower']),0) for a in data['leaves']]
 leaves=[];fail=[];tested=0;start=time.time()
 while stack and tested<max_tests:
  box,e6,e7,dep=stack.pop();a,b,c,d=box;t=(a+b)/2;u=(c+d)/2;radius=3*((b-a)+(d-c));g=e7-e6
  lo,record=frame_certificate(t,u,e7);tested+=1
  # H norm difference <=radius. Rank-six projection difference <=radius/(g-radius).
  # Seam-gauge factor changes by at most 2*radius; conjugation costs twice that.
  # For ||P_seam v|| use direct vector action on G* v: loss <=2*radius.
  lower=lo-radius/(g-radius)-2*radius-sym_loss
  if lower>F(1,100):leaves.append({'box':list(map(str,box)),'E6_upper':str(e6),'E7_lower':str(e7),'center_injectivity':str(lo),'global_injectivity':str(lower),'certificate':record})
  elif dep>=5:
   fail.append({'box':list(map(str,box)),'lower':str(lower)});break
  else:
   for x,y in ((a,t),(t,b)):
    for z,w in ((c,u),(u,d)):
     # Recompute exact spectral enclosures, not a nonrigorous gap extrapolation.
     _,_,h,l=verify((x+y)/2,(z+w)/2);stack.append(([x,y,z,w],h,l,dep+1))
  if tested%500==0:print(tested,'leaves',len(leaves),'remaining',len(stack),'seconds',time.time()-start,flush=True)
 out={'status':'PASS' if not stack and not fail else 'INCOMPLETE','tested':tested,'leaves':leaves,'remaining':len(stack),'fail':fail,'reference_gram':str(gref),'reference_symmetry_projector_bounds':list(map(str,dref)),'min_injectivity':str(min(F(a['global_injectivity']) for a in leaves)) if leaves else None,'scope':'finite 3x3 N3 phi=0; constant frame projected onto actual rank-six bundle; no rank-three claim'}
 (ROOT/'results/R22_global_frame.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],tested,len(leaves),out['min_injectivity'],flush=True)
if __name__=='__main__':run()
