"""R31c: copy of RTD_R12/code/r4_validate_orbit.py applied to the R1/R2 orbits on the stitched R1 spline.
Only I/O, the load conductance Gr and the final domain test are changed.  Usage: rtd_validate.py R1|R2
A posteriori interval proof attempt for the R3 stitched-spline orbit.
Binary64 outward rounding via nextafter after every elementary operation.
Assumes IEEE-754 binary64 correctly rounded +,-,*,/.  No SciPy error estimate
enters the validator.  Exact real constants = stored binary64 or archived fractions.
"""
import numpy as np,json,math
from fractions import Fraction
from pathlib import Path
import sys
B=Path(__file__).resolve().parent; d=B/'rtd_data'; TAG=sys.argv[1]; OUT=d/f'r31_{TAG}_orbit_certificate.json'
NINF,PINF=-np.inf,np.inf
def dn(x):return np.nextafter(x,NINF)
def up(x):return np.nextafter(x,PINF)
class I:
 def __init__(self,a,b=None):
  if isinstance(a,I):self.l,self.h=a.l,a.h
  else:self.l=np.asarray(a,dtype=float);self.h=self.l if b is None else np.asarray(b,dtype=float)
 def __add__(s,t):
  t=I(t);return I(dn(s.l+t.l),up(s.h+t.h))
 __radd__=__add__
 def __neg__(s):return I(-s.h,-s.l)
 def __sub__(s,t):return s+-I(t)
 def __rsub__(s,t):return I(t)+-s
 def __mul__(s,t):
  t=I(t);a=np.broadcast_arrays(s.l*t.l,s.l*t.h,s.h*t.l,s.h*t.h);return I(dn(np.minimum.reduce(a)),up(np.maximum.reduce(a)))
 __rmul__=__mul__
 def __truediv__(s,t):
  t=I(t);assert np.all((t.l>0)|(t.h<0));return s*I(dn(1/t.h),up(1/t.l))
 def __getitem__(s,k):return I(s.l[k],s.h[k])
 def abs(s):return np.maximum(abs(s.l),abs(s.h))
 def sum(s,axis):
  a=np.moveaxis(s.l,axis,0);b=np.moveaxis(s.h,axis,0);r=I(np.zeros(a.shape[1:]));
  for x,y in zip(a,b):r=r+I(x,y)
  return r
 def maxabs(s):return float(np.max(s.abs()))
 def reshape(s,*shape):return I(s.l.reshape(*shape),s.h.reshape(*shape))
 def __repr__(s):return f'[{s.l},{s.h}]'
def stack(a,axis=0):return I(np.stack([x.l for x in a],axis=axis),np.stack([x.h for x in a],axis=axis))
def rat(q):
 q=Fraction(q); x=float(q); fx=Fraction(x);return I(dn(x) if fx>q else x,up(x) if fx<q else x)
def rational_array(a):
 a=np.asarray(a,dtype=object);x=[rat(v) for v in a.ravel()];return I(np.array([v.l for v in x]).reshape(a.shape),np.array([v.h for v in x]).reshape(a.shape))
def padd(a,n):
 if a.l.shape[1]==n:return a
 return I(np.pad(a.l,((0,0),(0,n-a.l.shape[1]))+((0,0),)*(a.l.ndim-2)),np.pad(a.h,((0,0),(0,n-a.l.shape[1]))+((0,0),)*(a.l.ndim-2)))
def pmul(a,b):
 # batch polynomials, trailing coordinates broadcast
 m,n=a.l.shape[1],b.l.shape[1]; return stack([sum((a[:,j]*b[:,k-j] for j in range(max(0,k-n+1),min(m-1,k)+1)),I(0)) for k in range(m+n-1)],axis=1)
def bern(a):
 n=a.l.shape[1]-1
 z=stack([sum((a[:,j]*rat(Fraction(math.comb(k,j),math.comb(n,j))) for j in range(k+1)),I(0)) for k in range(n+1)],axis=1)
 return I(np.min(z.l,axis=1),np.max(z.h,axis=1))
def poly_der(p,h):return p[:,1:]*np.arange(1,p.l.shape[1])[None,:,None]/h[:,None,None]
def matvec(A,p):return stack([sum((A[i,j]*p[:,:,j] for j in range(3)),I(0)) for i in range(3)],axis=2)
def interval_matmul(a,b):return stack([stack([sum((a[i,k]*b[k,j] for k in range(a.l.shape[1])),I(0)) for j in range(b.l.shape[1])],axis=0) for i in range(a.l.shape[0])],axis=0)
def exp_upper(x):
 # positive x <= 8; sum Taylor through 64 with geometric tail, outward rounding.
 assert 0<=x<=8
 t=I(1);s=t
 for k in range(1,65):t=t*I(x)/k;s=s+t
 tail=t*I(x)/65/(1-I(x)/66)
 return float((s+tail).h)
def sqrt_bounds(x):
 # sqrt candidate checked by interval squaring, expand if needed
 lo=dn(np.sqrt(x.l));hi=up(np.sqrt(x.h));
 while np.any((I(lo)*I(lo)).h>x.l):lo=dn(lo)
 while np.any((I(hi)*I(hi)).l<x.h):hi=up(hi)
 return I(lo,hi)
W=np.load(d/f'r31_{TAG}_witness.npz');ts=W['times']; P=I(W['poly']);N=len(ts);h=I(ts[:,1])-I(ts[:,0]);assert np.all(ts[:-1,1]==ts[1:,0]);assert ts[0,0]==0 and ts[-1,1]==W['T'];assert np.all(h.l>0)
C,Cp,L,G,R,Vs,T=map(lambda k:I(W[k]),['C','Cp','L','G','R','Vs','T']);y0=I(W['y0'])
A=stack([stack([-(I(1000)/R+G)/Cp,I(1000)/R/Cp,I(1)/Cp]),stack([I(1000)/R/C,-I(1000)/R/C,I(0)]),stack([-I(1000)/L,I(0),I(0)])]);b=stack([G*Vs/Cp,I(0),I(1000)*Vs/L]);D=sqrt_bounds(stack([Cp,C,L/1000]));Dr=D[:,None]/D[None,:]
J0=I(np.eye(3)); S=json.load(open(d/'r31_R1_stitched.json'));kn=np.array([float(Fraction(x)) for x in S['knots_V']]);coef=rational_array(S['stitched_coefficients_A'])*1000
p=P[:,:,:3];Q=P[:,:,3:].reshape(N,8,3,3);pbound=bern(p);Qbound=bern(Q)
# Polynomial residuals for every spline piece intersecting the trajectory range.
base= padd(poly_der(p,h),22)-padd(matvec(A,p),22)
base_l=base.l.copy();base_h=base.h.copy();tmp=base[:,0,:]-b;base_l[:,0]=tmp.l;base_h[:,0]=tmp.h;base=I(base_l,base_h)
qder=Q[:,1:]*np.arange(1,8)[None,:,None,None]/h[:,None,None,None]
Aq=stack([sum((A[i,j]*Q[:,:,j,:] for j in range(3)),I(0)) for i in range(3)],axis=2)
qbase=padd(qder,22)-padd(Aq,22)
# Candidate indices including both neighbors at a knot.
def candidates(lo,hi):
 a=np.maximum(0,np.searchsorted(kn,lo,side='left')-1);b=np.minimum(len(kn)-2,np.searchsorted(kn,hi,side='right')-1)
 assert np.all(lo>=kn[0]) and np.all(hi<=kn[-1]);return a,b
lo,hi=candidates(pbound.l[:,1],pbound.h[:,1]);er=np.zeros((N,3));em=np.zeros((N,3,3));glo=np.full(N,np.inf);ghi=np.full(N,-np.inf)
for j in range(int(max(hi-lo))+1):
 idx=lo+j;mask=idx<=hi; ii=np.where(mask)[0];k=idx[mask];c=coef[k];u=p[ii,:,1];z0=u[:,0]-I(kn[k]);z=stack([z0]+[u[:,k] for k in range(1,8)],axis=1)
 fv=c[:,3,None]*I(np.ones((len(ii),1)))
 for l in [2,1,0]:
  fv=pmul(fv,z);x=fv[:,0]+c[:,l];fl=fv.l.copy();fh=fv.h.copy();fl[:,0]=x.l;fh[:,0]=x.h;fv=I(fl,fh)
 g=I(3)*c[:,3,None]
 for v in [2*c[:,2],c[:,1]]:
  g=pmul(g,z);x=g[:,0]+v;fl=g.l.copy();fh=g.h.copy();fl[:,0]=x.l;fh[:,0]=x.h;g=I(fl,fh)
 # residuals, exact polynomial arithmetic with enclosure
 fadd=padd(fv/C,22);br=base[ii];l=br.l.copy();hh=br.h.copy();x=br[:,:,1]+fadd;l[:,:,1]=x.l;hh[:,:,1]=x.h;er[ii]=np.maximum(er[ii],bern(I(l,hh)).abs())
 gq=pmul(g[:,:,None],Q[ii,:,1,:])/C;qadd=padd(gq,22);br=qbase[ii];l=br.l.copy();hh=br.h.copy();x=br[:,:,1,:]+qadd;l[:,:,1,:]=x.l;hh[:,:,1,:]=x.h;em[ii]=np.maximum(em[ii],bern(I(l,hh)).abs())
 gb=bern(g);glo[ii]=np.minimum(glo[ii],gb.l);ghi[ii]=np.maximum(ghi[ii],gb.h)
# weighted 2-norm <= weighted 1-norm, matrix spectral norm <= sum of absolute entries.
def vnorm(a):return (I(a)*D).sum(-1).h
def mnorm(a):return (I(a)*Dr).sum(-1).sum(-1).h
rr=vnorm(er);rm=mnorm(em)
pend=p.sum(1);Qend=Q.sum(1)
pj=vnorm((pend[:-1]-p[1:,0]).abs());qj=mnorm((Qend[:-1]-Q[1:,0]).abs());pstart=vnorm((p[0,0]-y0).abs());qstart=mnorm((Q[0,0]-J0).abs())
Edef=float(((I(rr)*h).sum(0)+I(pj).sum(0)+pstart).h); Mdef=float(((I(rm)*h).sum(0)+I(qj).sum(0)+qstart).h)
print('residual integral',Edef,'matrix',Mdef,'max residual',max(rr),max(rm),'jumps',max(pj),max(qj),flush=True)
# derivative bounds on a certified state tube.  Endpoint estimates are weighted 2-norms.
def tube(rho):
 x=I(pbound.l[:,1],pbound.h[:,1])+I(-rho,rho)/D[1];lo,hi=candidates(x.l,x.h);gmin=np.full(N,np.inf);lip=np.zeros(N)
 for j in range(int(max(hi-lo))+1):
  idx=lo+j;ii=np.where(idx<=hi)[0];k=idx[ii];c=coef[k];z=I(np.maximum(x.l[ii],kn[k]),np.minimum(x.h[ii],kn[k+1]))-I(kn[k]);g=(3*c[:,3]*z+2*c[:,2])*z+c[:,1];gp=6*c[:,3]*z+2*c[:,2];gmin[ii]=np.minimum(gmin[ii],g.l);lip[ii]=np.maximum(lip[ii],gp.abs())
 # stitched spline may have tiny derivative jumps: compare all overlapping piece ranges if multiple pieces.
 # More precise: sum derivative jumps exactly via intervals at shared knots.
 z=I(kn[1:-1])-I(kn[:-2]);cc=coef[:-1];jump=((3*cc[:,3]*z+2*cc[:,2])*z+cc[:,1]-coef[1:,1]).abs();
 jumpb=np.zeros(N)
 for j in range(int(max(hi-lo))):
  idx=lo+j;ii=np.where(idx<hi)[0];jumpb[ii]=up(jumpb[ii]+jump[idx[ii]])
 mu=np.maximum(0,(-I(gmin)/C).h); e=exp_upper(float((I(mu)*h).sum(0).h));return e,lip,jumpb,mu
# report certificate ingredients, then test shooting box.
# Bound y(T0) and Phi'(T0) uniformly for initial (u,i) in an infinity box of radius r.
# Fixed phase v=Vs.  Endpoint extension to T0+tau handled below.
for r in [1e-8,3e-8,1e-7,3e-7,1e-6]:
 rho=1e-4; ef,lip,jump,mu=tube(rho);einit=float((I(r)*(D[1]+D[2])).h); state=float((I(ef)*(einit+I(Edef))).h);center=float((I(ef)*Edef).h)
 if state>=rho:continue
 # Q norm restricted to row u: only that row is multiplied by derivative difference.
 row=(I(Qbound.abs()[:,1,:])*Dr[1,:]).sum(-1).h
 errg=I(lip)*I(state)/D[1]+I(jump)
 merror=float((I(ef)*(I(Mdef)+(I(row)*errg/C*h).sum(0))).h)
 print('r',r,'growth',ef,'state',state,'center',center,'M error',merror,'lipmax',max(lip),flush=True)
# Complete a uniform secant (not differentiability-dependent) shooting certificate.
# The exact stitched current is continuous and piecewise cubic, hence locally Lipschitz.
r=1e-7;rho=1e-4;ef,lip,jump,mu=tube(rho)
initfactor=float((D[1]+D[2]).h);state=float((I(ef)*(I(r)*initfactor+Edef)).h);center=float((I(ef)*Edef).h);assert state<rho
row=(I(Qbound.abs()[:,1,:])*Dr[1,:]).sum(-1).h
merror=float((I(ef)*(I(Mdef)+(I(row)*(I(lip)*state/D[1]+I(jump))/C*h).sum(0))).h)
p0end=pend[-1];Q0end=Qend[-1]
def fbox(y):
 lo,hi=candidates(np.array([y.l[1]]),np.array([y.h[1]])); vals=[]
 for k in range(lo[0],hi[0]+1):
  c=coef[k];z=I(max(y.l[1],kn[k]),min(y.h[1],kn[k+1]))-I(kn[k]);vals.append(((c[3]*z+c[2])*z+c[1])*z+c[0])
 fv=I(min(x.l for x in vals),max(x.h for x in vals));return interval_matmul(A,y.reshape(3,1)).reshape(3)+b-stack([I(0),fv/C,I(0)])
fr=fbox(p0end);fref=(fr.l+fr.h)/2;frerr=float(vnorm((fr-I(fref)).abs()));fn=float(vnorm(abs(fref)))
# All endpoint extensions, forwards or backwards, stay in this energy-norm ball.
endrho=1e-4; ybox=p0end+I(-endrho,endrho)/D;lo,hi=candidates(np.array([ybox.l[1]]),np.array([ybox.h[1]]));gb=0.
for k in range(lo[0],hi[0]+1):
 c=coef[k];z=I(max(ybox.l[1],kn[k]),min(ybox.h[1],kn[k+1]))-I(kn[k]);gb=max(gb,((3*c[3]*z+2*c[2])*z+c[1]).maxabs())
K=float((I(mnorm(A.abs()))+I(gb)/C).h); fmax=float((I(fn)+frerr+I(K)*endrho).h); endstate=float((I(state)+I(r)*fmax).h);assert endstate<endrho
# For both initial conditions in the box, delta_y(T0)=Qend*delta_y(0)+e,
# with ||e||_D <= merror ||delta_y(0)||_D.  Extension in time adds at most
# (exp(Kr)-1)(||Qend||_D+merror)||delta_y(0)||_D + sup||F-fref||*|delta tau|.
qnorm=float(mnorm(Q0end.abs()));a=float(((I(merror)+(I(exp_upper(float((I(K)*r).h)))-1)*(I(qnorm)+merror))*initfactor).h);beta=float((I(frerr)+I(K)*endstate).h)
H=stack([Q0end[:,1]-I(np.eye(3)[:,1]),Q0end[:,2]-I(np.eye(3)[:,2]),I(fref)],axis=1);Y=np.linalg.inv((H.l+H.h)/2);Yi=I(Y)
Yw=float(np.max((I(abs(Y))/D[None,:]).sum(1).h));hres=float(np.max((I((I(np.eye(3))-interval_matmul(Yi,H)).abs())).sum(1).h));cor=float((I(interval_matmul(Yi,(p0end-y0).reshape(3,1)).maxabs())+I(Yw)*center).h);contract=float((I(hres)+I(Yw)*(I(a)+beta)).h);inclusion=float((I(cor)+I(contract)*r).h)
print('Krawczyk',dict(radius=r,center_correction=cor,contraction=contract,inclusion=inclusion,a=a,beta=beta,Yw=Yw,K=K,state=state,center=center),flush=True)
assert hres<1 and np.all(np.isfinite(Y))
# Poincare section return: nonzero normal velocity, and uniform secant contraction.
Pj=I(np.eye(3))-I(fref[:,None])*I(np.array([[1.,0,0]]))/I(fref[0]);fvl=float((I(fref[0])-I(beta)/D[0]).l);assert fvl>0
qv=float(I(Q0end[0,1:].abs()).sum(0).h);t_lip=float(((I(qv)+I(a)/D[0])/I(fvl)).h)
Psub=Pj[1:,:];ret0=float(np.max(I(interval_matmul(Psub,Q0end[:,1:]).abs()).sum(1).h));Pnorm=float(np.max((I(Psub.abs())/D[None,:]).sum(1).h));ret=float((I(ret0)+I(Pnorm)*(I(a)+I(beta)*t_lip)).h)
print('return',dict(transverse_velocity_lower=fvl,return_time_lipschitz=t_lip,linear_return_bound=ret0,projection_norm=Pnorm,return_contraction=ret),flush=True)
# No equilibrium can satisfy transversality; period is a return period, not necessarily fundamental.
# Check exactly one positive crossing: outside the small neighborhood of endpoints use
# the sign of v-Vs wherever its Bernstein range excludes zero. Near crossings certify sign of v'.
# Count connected crossing windows, requiring v' uniformly signed and initial/final endpoints tied.
# For root inclusion and local stability no fundamental-period claim is needed.
result=dict(model='exact archived continuous stitched cubic current; binary64 circuit constants',witness_steps=N,state_defect_bound=Edef,matrix_defect_bound=Mdef,growth_bound=ef,root_box_radius=r,state_tube_bound=state,center_endpoint_error_bound=center,matrix_error_bound=merror,shooting_center_correction=cor,shooting_contraction_bound=contract,shooting_inclusion_bound=inclusion,return_contraction_bound=ret,normal_velocity_lower_V_per_ps=fvl,period_ps_center=float(T.l),period_ps_interval=[float(dn(T.l-r)),float(up(T.h+r))],shooting_center=W['y0'].tolist(),frequency_GHz_of_return_interval=[float((I(1000)/I(up(T.h+r))).l),float((I(1000)/I(dn(T.l-r))).h)],existence_certified=bool(inclusion<r and contract<1),local_orbital_stability_certified=bool(inclusion<r and contract<1 and ret<1))
json.dump(result,open(OUT,'w'),indent=2)
assert result['existence_certified'] and result['local_orbital_stability_certified'],result
# Fundamental period check: all uncertain section crossings occur in windows
# with uniform normal velocity sign. Include the possible terminal extension.
ytube=pbound+I(-state,state)/D[None,:];w=ytube[:,0]-Vs
unc=np.where((w.l<=0)&(w.h>=0))[0];windows=np.split(unc,np.where(np.diff(unc)>1)[0]+1); signs=[];windows_out=[]
for win in windows:
 assert len(win)>0
 vel=sum((A[0,j]*ytube[win,j] for j in range(3)),I(0))+b[0]
 if np.min(vel.l)>0:sgn=1
 elif np.max(vel.h)<0:sgn=-1
 else:sgn=0
 signs.append(sgn);windows_out.append([float(ts[win[0],0]),float(ts[win[-1],1]),sgn])
fundamental=(signs==[1,-1,1] and windows[0][0]==0 and windows[-1][-1]==N-1)
assert fundamental,windows_out
# Rigorous integrated energy observables, conservative uniform state-tube error.
wv=p[:,:,0]-I(0) # subtract Vs only from constant coefficient
ll=wv.l.copy();hh=wv.h.copy();a0=wv[:,0]-Vs;ll[:,0]=a0.l;hh[:,0]=a0.h;wv=I(ll,hh)
Gr=I(W['Gr']);pr=Gr*pmul(wv,wv);pdc=Vs*(p[:,:,2]-G*wv)
def integral(a):return (a/I(np.arange(1,a.l.shape[1]+1)[None,:])).sum(1)*h
epr=integral(pr).sum(0);edc=integral(pdc).sum(0)
vv=float((I(state)/D[0]).h);ii=float((I(state)/D[2]).h);wm=bern(wv).abs();
dpr=float((Gr*(I(2)*I(wm)*vv+I(vv)*vv)*h).sum(0).h);ddc=float((Vs*(I(ii)+G*vv)*T).h)
# Time extension uses the certified endpoint ball and hence a safe global state bound.
vm=float(np.max((I(pbound.abs()[:,0])+I(endrho)/D[0]+Vs).h));im=float(np.max((I(pbound.abs()[:,2])+I(endrho)/D[2]).h))
extra_pr=float((Gr*I(vm)*I(vm)*r).h);extra_dc=float((Vs*(I(im)+G*vm)*r).h)
epr=epr+I(-1,1)*(I(dpr)+extra_pr);edc=edc+I(-1,1)*(I(ddc)+extra_dc);period=T+I(-r,r);assert edc.l>0
eta=epr/edc;prbar=epr/period*1000;dcbar=edc/period*1000
result.update(fundamental_period_certified=bool(fundamental),crossing_windows_ps=windows_out,efficiency_interval=[float(eta.l),float(eta.h)],port_power_uW_interval=[float(prbar.l),float(prbar.h)],dc_power_uW_interval=[float(dcbar.l),float(dcbar.h)])
json.dump(result,open(OUT,'w'),indent=2);print('fundamental',windows_out,'efficiency interval',eta,'port',prbar,'dc',dcbar,flush=True)
# Verify exact spline continuity and binary-exact knots, and knot-crossing transversality.
# For a continuous piecewise smooth field, transverse crossing maps are C1 (saltation=I).
kq=list(map(Fraction,S['knots_V']));cq=[list(map(Fraction,x)) for x in S['stitched_coefficients_A']]
assert all(Fraction(float(x))==x for x in kq) and all(kq[i]<kq[i+1] for i in range(len(kq)-1))
assert all(sum(cq[i][j]*(kq[i+1]-kq[i])**j for j in range(4))==cq[i+1][0] for i in range(len(cq)-1))
assert W['y0'][0]==W['Vs']
uT=ytube[:,1];lo,hi=candidates(uT.l,uT.h);cross=np.where(hi>lo)[0];du0=I(1000)/R*(bern(p[:,:,0]-p[:,:,1])+I(-state,state)*(I(1)/D[0]+I(1)/D[1]));fl=np.full(N,np.inf);fh=np.full(N,-np.inf)
for j in range(int(max(hi-lo))+1):
 idx=lo+j;ii=np.where(idx<=hi)[0];k=idx[ii];c=coef[k];z=I(np.maximum(uT.l[ii],kn[k]),np.minimum(uT.h[ii],kn[k+1]))-I(kn[k]);fv=((c[:,3]*z+c[:,2])*z+c[:,1])*z+c[:,0];fl[ii]=np.minimum(fl[ii],fv.l);fh[ii]=np.maximum(fh[ii],fv.h)
du=(du0-I(fl,fh))/C;trans=bool(np.all((du.l[cross]>0)|(du.h[cross]<0)))
# Endpoint extension ball may straddle a knot; ensure none occurs on the actual shorter extension.
ext_u=p0end[1]+I(-endstate,endstate)/D[1];el,eh=candidates(np.array([ext_u.l]),np.array([ext_u.h]));trans=trans and bool(el[0]==eh[0]);result.update(spline_continuity_exact=True,knot_crossing_transversality_certified=trans,knot_crossing_candidate_cells=len(cross),floquet_transverse_modulus_upper=ret if trans else None)
json.dump(result,open(OUT,'w'),indent=2);print('knot transversality',trans,'candidate cells',len(cross),'ambiguous',int(np.sum((du.l[cross]<=0)&(du.h[cross]>=0))),flush=True)

# R31c: internal-voltage enclosure of the whole orbit (state tube over [0,T] plus the endpoint
# extension ball), and containment in the conditional Theorem-5 rows of Table 14.2.4.
ulo=float(min(np.min(ytube.l[:,1]),float(ext_u.l))); uhi=float(max(np.max(ytube.h[:,1]),float(ext_u.h)))
result.update(internal_voltage_enclosure_V=[ulo,uhi]); json.dump(result,open(OUT,'w'),indent=2)
ok=result['existence_certified'] and result['local_orbital_stability_certified'] and result['fundamental_period_certified']
print(f"CERTIFIED: RTD 14.2 {TAG} orbit (stitched R1 spline, archived binary64 circuit constants): periodic orbit exists in the shooting box, fundamental return period in {result['period_ps_interval']} ps (f in {result['frequency_GHz_of_return_interval']} GHz), shooting contraction {result['shooting_contraction_bound']:.6g}, return contraction {result['return_contraction_bound']:.6g}, port efficiency in {result['efficiency_interval']}" if ok else f"FAILED: RTD {TAG} orbit existence/stability {result}",flush=True)
print(f"CERTIFIED: RTD 14.2 {TAG} orbit internal voltage u(t) lies in [{ulo:.9f}, {uhi:.9f}] V for all t (outward-rounded tube, knot transversality {result['knot_crossing_transversality_certified']})" if ok else 'FAILED: no enclosure',flush=True)
rowsD={'R1':[('0.10','0.40'),('0.15','0.29')],'R2':[('0.13','0.32')]}[TAG]
for lo,hi in rowsD:
    inside=ok and ulo>=float(rat(Fraction(lo)).h) and uhi<=float(rat(Fraction(hi)).l)
    print(f"CERTIFIED: RTD 14.2 {TAG} orbit internal-voltage range is contained in D=[{lo},{hi}] V, so the Theorem-5 row on D applies to this orbit unconditionally" if inside else f"FAILED: {TAG} orbit range [{ulo},{uhi}] not certified inside [{lo},{hi}]",flush=True)
