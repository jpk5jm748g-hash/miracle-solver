"""Outward interval verification of uniform relay scalar map; no Maxwell claim."""
import json
from mpmath import iv, mp
from pathlib import Path
iv.dps=60; mp.dps=75
v=iv.mpf
A=v('.024')**2; L=v('.005'); b=v('.02'); k=v('0.00008617333262145'); d=v('.035'); a0=v('200'); Ep=v('1.215'); Ef=v('1.24125'); Is=v('1.602176634e-19')*Ep/v('1e-27'); ret=iv.sqrt(v('.988')*v('.997')); drive=iv.sqrt(v('.24')); q=v('.999'); xi=v('.0002'); S=2*A+4*v('.024')*L; sig=v('5.670374419e-8'); eps=v('.01'); G=v('1e-5'); H0=v('.001')
X=v(['46.5','48.3']); T=v(['78.15','79.35']); E=v(['.88','.90']); Z=v(['.989','.991']); wX=v('.9'); wT=v('.6')
# Stable monotone endpoint evaluation, avoid dependency in p and eta.
def p(t):return 1/(1+iv.exp(d/(k*t)))
def eta(e,z):return q*e/(1-q*(1-e)*z)
def heat(t):return H0+G*(300-t)+eps*sig*S*(v(300)**4-t**4)+xi*20
# eta increasing in e,z; evaluate corners.
elo=eta(E.a,Z.a);ehi=eta(E.b,Z.b); g=v([( (1-xi)*elo*Ef/Ep-1).a,((1-xi)*ehi*Ef/Ep-1).b]);
pp=p(T); dp=(d/k)*pp*(1-pp)/T**2; a=a0*pp; amax=a.b
I0=X**2/A; J=v([(I0.a*iv.exp(-(amax+b)*L)).a,I0.b]); u=J/Is; den=1+(1+pp)*u
# dI/dz=-f, f_I >=0. For the amplitude dynamics, radial derivative nonnegative if saturation <=1.
assert ((1+pp)*u).b<1
fT=a0*dp*J*(1+u)/den**2; FT=ret*L*a0*dp*X*(1+u)/den**2/2
# local cooling density g f_active-b I, differential w.r.t. I:
qI=g*a/den**2-b; qIabs=max(abs(qI.a),abs(qI.b)); qX=2*X.b*L*qIabs
# I_T <=0, magnitude <= L*fTmax. qT >= A*L*(g*fTmin-|qI|max*L*fTmax) plus decreasing external H.
qTmin=(A*L*(g.a*fT.a-qIabs*L*fT.b)+G+4*eps*sig*S*T.a**3).a
qTmax=(A*L*(g.b*fT.b+qIabs*L*fT.b)+G+4*eps*sig*S*T.b**3).b
assert ret.b+FT.b*wT/wX<1
assert qTmin>qX.b*wX/wT
# Thermal update constant capacity, step 2m/c. positivity derivative.
C0=v('.3')*v(79)**3/(v(79)**3+100**3)*(A*L/v('.005')**3); dt=2/v('299792458'); h=dt/C0
assert h*qTmax<1
# Exact homogeneous column implicit s + a/b log(1+b*u*(1-exp(-s))/(a+b+b*u*exp(-s)))=(a+b)L.
# For exact x,T endpoints, bisection of strictly increasing function by interval signs.
def point(x,t,gg=None):
 x=v(str(x)); t=v(str(t)); pp=p(t); a=a0*pp; i=x*x/A; isat=Is/(1+pp); uu=i/isat; aa=a+b
 def f(s):
  j=uu*iv.exp(-s); lr=iv.ln(1+b*uu*(1-iv.exp(-s))/(aa+b*j)); return s+a/b*lr-aa*L
 denom=2**145; lo=0; hi=denom
 assert f(v(0)).b<0 and f(v(1)).a>0
 for _ in range(145):
  mid=(lo+hi)//2; fmid=f(v(mid)/v(denom))
  if fmid.b<0:lo=mid
  elif fmid.a>0:hi=mid
  else:break
 ss=v([(v(lo)/v(denom)).a,(v(hi)/v(denom)).b]); j=uu*iv.exp(-ss); lr=iv.ln(1+b*uu*(1-iv.exp(-ss))/(aa+b*j)); R=A*a*isat/b*lr; B=A*i*(1-iv.exp(-ss))-R
 return ret*x*iv.exp(-ss/2)+drive-x,(g if gg is None else gg)*R-B-heat(t),R,B
# exact endpoint signs and uniform inward thermal margins
fl=point('46.5','79.35')[0];fh=point('48.3','78.15')[0];ql=point('47.4','78.15')[1]+qX.b*wX;qh=point('47.4','79.35')[1]-qX.b*wX
assert fl.a>0 and fh.b<0 and ql.b<0 and qh.a>0
# Rate bound weighted norm (sampled map). Delay-free; exact reduced map with frozen temperature each pass.
opt=ret.b+FT.b*wT/wX; therm=1-h*(qTmin-qX.b*wX/wT); rho=max(opt.b,therm.b)
assert rho<1
out={k:str(x) for k,x in dict(x_box=X,T_box=T,e_box=E,recycle_box=Z,g=g,ret=ret,FT=FT.b,Qx=qX.b,QT_min=qTmin,QT_max=qTmax,flow_inward_low=fl,flow_inward_high=fh,heat_inward_low=ql,heat_inward_high=qh,optical_contraction=opt,thermal_contraction=therm,C_J_K=C0,dt_s=dt,rho=rho,decay_rate_lower=(qTmin-qX.b*wX/wT)/C0).items()};# Independently bracket the exact equilibrium at extremal and nominal constants.
# Since F_T<0, F_x<1, x*(T) is decreasing; along this branch Q' >= QT-|Qx|FT/(1-ret)>0.
assert qTmin-qX.b*FT.b/(1-ret.b)>0
roots=[]
for e,z,lo,hi in [('.88','.989','78.9836','78.9837'),('.90','.991','78.5416','78.5417'),('.89','.99','78.7485','78.7486')]:
 gg=(1-xi)*eta(v(e),v(z))*Ef/Ep-1
 signs=[]
 for t in [lo,hi]:
  # Bracket x*(T) by signs of F-x; exact dyadic grid spanning [46,49].
  low=0; high=2**32
  def xx(i):return mp.mpf(46)+mp.mpf(3)*i/(2**32)
  for _ in range(32):
   mid=(low+high)//2; fval=point(mp.nstr(xx(mid),70),t,gg)[0]
   if fval.a>0:low=mid
   elif fval.b<0:high=mid
   else:break
  xlo=mp.nstr(xx(low),70); xhi=mp.nstr(xx(high),70)
  assert point(xlo,t,gg)[0].a>0 and point(xhi,t,gg)[0].b<0
  qm=point(xlo,t,gg)[1];err=qX.b*(v(xhi)-v(xlo)); qq=qm+v([-err.b,err.b]); signs.append(str(qq))
  if t==lo:assert qq.b<0
  else:assert qq.a>0
 roots.append(dict(e=e,z=z,T_interval=[lo,hi],net_endpoint_intervals=signs))
out['root_brackets']=roots
out['scope']='Exact scalar uniform image-relay slab map, constant heat capacity, fixed q/e/z, fixed conservative extra heat, no delays or spatial temperature modes. Interval box is invariant and contraction uniform over parameter range.'
Path('r06_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
