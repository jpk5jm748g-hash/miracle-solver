"""Exact enrichment on the R28 smooth torus. Numerical linear solve proposes increments only.
The R30 stored trial fields are reproduced unchanged before extension.
"""
from r30_polynomial_certificate import *
import argparse
from pathlib import Path
from scipy.linalg import eigh
# Reuse the original basis ordering and its stored rational coefficients.
src=Path(__file__).with_name('r30_polynomial_certificate.py').read_text()
src=src[src.index('def solve(parity,'):src.index("if __name__=='__main__':")]
src=src[:src.index(" return {'parity':")]+" return g,u,tau,lb,upper\n"
exec(compile(src,'r30_field_reconstruction','exec'))
X,Y,Q=[mon(tuple(int(i==j) for i in range(3))) for j in range(3)]
xc=add(X,sc(one,-1));bx=add(sc(one,F(1,256)),sc(mul(xc,xc),-1));by=add(sc(one,F(1,16)),sc(mul(Y,Y),-1))
bz=add(sc(one,F(9,256)),sc(mul(Q,Q),-1))
# Piecewise linear hats, even plateau or odd ramp, continuous at subregion ends.
hat_even=(add(sc(Q,16),sc(one,3)),one,add(sc(Q,-16),sc(one,3)))
hat_odd=(sc(hat_even[0],-1),sc(Q,8),hat_even[2])
def local_xy_z(p,hat):return (Z,*(mul(p,h) for h in hat))
def loc(p):return (Z,p,p,p)
def cross(a,b):return [add(mul(a[(i+1)%3],b[(i+2)%3]),sc(mul(a[(i+2)%3],b[(i+1)%3]),-1)) for i in range(3)]
tvec=[sc(Q,-2),Z,sc(X,2)];vvec=cross(tvec,[der(boundary,i) for i in range(3)])
def p_bilinear(u,v):
 a=qpair(strain(u),strain(v));m=dot(u,v)
 return pairadd(a,(F(0),2*alpha*m[0]+L*boxinner(u[2],v[2]))),2*alpha*m[1]
def p_eval(u,v):
 a,b=p_bilinear(u,v);return ev(a)+b/Pmid
def p_bound(g,u):
 a,b=p_bilinear(u,u);J=pairadd(pairsc(dot(g,u),2),pairsc(a,-1));return (low(J)-max(b/Plo,b/Phi))/2
def stress_eval(t,s):return ev(pairadd(stress_pair(t,s),wp(div(t),div(s))))
def d_bound(g,t):
 r=[aa(x,y) for x,y in zip(g,div(t))];return high(pairadd(stress_pair(t,t),wp(r,r)))/2
def update(base,basis,gram,rhs):
 n=len(basis);A=np.zeros((n,n));b=np.array([float(rhs(x)) for x in basis])
 for i in range(n):
  for j in range(i+1):A[i,j]=A[j,i]=float(gram(basis[i],basis[j]))
 di=np.sqrt(np.diag(A));H=A/di[:,None]/di[None,:];e,V=eigh(H);keep=e>1e-10
 x=V[:,keep]@((V[:,keep].T@(b/di))/e[keep])/di
 coeff=[F(round(float(y)*10**10),10**10) for y in x];inc=combo(basis,coeff)
 return [aa(a,b) for a,b in zip(base,inc)],coeff

def ubasis(p):
 out=[]
 for i in range(3):
  for k in itertools.product(range(3),range(2)):
   if sum(k)>2 or k[1]%2!=(i==1):continue
   pol=mul(mul(bx,by),mul(sc(one,1) if k[0]==0 else (xc if k[0]==1 else mul(xc,xc)),mon((0,k[1],0))))
   for zh in [0,1]:
    # odd/even hat and optional even z factor; preserve parity.
    hp=p^(i!=2);hat=hat_odd if hp else hat_even
    if zh:hat=tuple(mul(h,bz) for h in hat)
    u=[pp(Z)]*3;u[i]=local_xy_z(pol,hat);out.append(u)
 return out

def tbasis(p):
 out=[]
 # New exact boundary tangential tensor directions.
 for k in mons(2):
  if k[1]%2==1 and k[2]%2==p:
   out.append([pp(mul(add(mul(tvec[i],vvec[j]),mul(vvec[i],tvec[j])),mon(k))) for i,j in comps])
  if k[1]%2==0 and k[2]%2==(p^1):
   out.append([pp(mul(mul(vvec[i],vvec[j]),mon(k))) for i,j in comps])
 # Local stress supported on whole cuboid, with all required normal factors.
 for c,(i,j) in enumerate(comps):
  pol=one
  if 0 in (i,j):pol=mul(pol,bx)
  if 1 in (i,j):pol=mul(pol,by)
  py=(i==1)^(j==1);pz=p^1^(i==2)^(j==2)
  if py:pol=mul(pol,Y)
  for xpow in [0,1]:
   pp0=mul(pol,xc) if xpow else pol
   hat=hat_odd if pz else hat_even
   t=[pp(Z)]*6;t[c]=local_xy_z(pp0,hat);out.append(t)
 return out

def run(p,row,stored=None):
 g,u0,t0,l0,h0=solve(p,9,7,row)
 assert l0==F(row['lower_exact']) and h0==F(row['upper_exact'])
 ub=ubasis(p);tb=tbasis(p);print('new basis',p,len(ub),len(tb),flush=True)
 if stored:
  pc=list(map(F,stored['primal_increment']));tc=list(map(F,stored['stress_increment']));assert len(pc)==len(ub) and len(tc)==len(tb)
  u=[aa(a,b) for a,b in zip(u0,combo(ub,pc))];t=[aa(a,b) for a,b in zip(t0,combo(tb,tc))]
 else:
  u,pc=update(u0,ub,p_eval,lambda v:ev(dot(g,v))-p_eval(u0,v));print('primal',p,flush=True)
  residual=[aa(x,y) for x,y in zip(g,div(t0))]
  t,tc=update(t0,tb,stress_eval,lambda v:-ev(pairadd(stress_pair(t0,v),wp(residual,div(v)))));print('dual',p,flush=True)
 l,h=p_bound(g,u),d_bound(g,t)
 assert l<=h
 print('NEW',p,float(l0),float(h0),float(l),float(h),flush=True)
 return {'parity':p,'lower_exact':str(l),'upper_exact':str(h),'lower':float(l),'upper':float(h),'primal_increment':list(map(str,pc)),'stress_increment':list(map(str,tc)),'previous_lower':str(l0),'previous_upper':str(h0)}
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--verify',action='store_true');args=ap.parse_args();path=Path('results/r31_enriched.json');old=json.loads(Path('results/r30_polynomial_high_certificate.json').read_text())['rows'];saved=json.loads(path.read_text())['rows'] if args.verify else [None,None];rows=[run(p,old[p],saved[p]) for p in range(2)]
 if args.verify:assert all(r[k]==s[k] for r,s in zip(rows,saved) for k in ('lower_exact','upper_exact'));print('REPLAY PASS')
 else:path.write_text(json.dumps({'scope':__doc__,'rows':rows},indent=2)+'\n')
