"""Outward mpmath interval certificate: 4 nonlinear JJs, reciprocal inductive loading.
No sampling, no external solver; exact declared lumped classical model.
"""
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
import certify as base
import json
iv.dps=50; I=iv.mpf; n=4; b=I('.014'); k=I(3); beta=I('.5'); mu=I('.733')
base.N=n;base.D=tuple(tuple((1 if i in (0,n-1) else 2) if i==j else (-1 if abs(i-j)==1 else 0) for j in range(n)) for i in range(n));base.b=b;base.k=k;base.beta=beta
p0=iv.atan2(b,iv.sqrt(1-b*b)); q=p0+2*iv.pi
# Rational inverse via Gauss-Jordan (not a numerical inverse).
G=[[F(3,2)*(i==j)+3*base.D[i][j] for j in range(n)] for i in range(n)]
aug=[r+[F(i==j) for j in range(n)] for i,r in enumerate(G)]
for i in range(n):
 z=aug[i][i];assert z>0;aug[i]=[v/z for v in aug[i]]
 for j in range(n):
  if j!=i:
   z=aug[j][i];aug[j]=[a-z*c for a,c in zip(aug[j],aug[i])]
Gi=[r[n:] for r in aug];assert all(sum(G[i][l]*Gi[l][j] for l in range(n))==int(i==j) for i in range(n) for j in range(n))
weights=[I(Gi[i][i].numerator)/I(Gi[i][i].denominator) for i in range(n)]
assert I('1.155').a>(2/iv.sqrt(3)).b
assert mu.a>((iv.sqrt(1+4*beta)-1)/(2*beta)).b

def rho(t):return max(I('.3'),I('1.2')*iv.exp(-I('.15')*max(I(0),t-I(5))))
def norm0(e):return iv.sqrt(sum(x**2 for x in e[:n])+k*sum((e[j+1]-e[j])**2 for j in range(n-1))+beta*sum(x**2 for x in e[n:])).b
def norm1(e):return iv.sqrt(I('1.5')*sum(x**2 for x in e[:n])+k*sum((e[j+1]-e[j])**2 for j in range(n-1))+beta*sum((e[j+n]+e[j])**2 for j in range(n))).b
center=[p0.mid]*n+[I(0)]*n;r=norm0([p0-c for c in center[:n]]+[I(0)]*n)
steps=[];vmax=I(0);pmax=I(0);dmax=I(0);pulse_end=None;tick=0;nsteps=0;order=12;Htick=4000
while tick<Htick:
 step=1 if tick<1000 else 5;h=I(step)/200;t=I(tick)/200;t2=I(tick+step)/200
 u=[I(55) if tick<96 else I(0)]+[I(0)]*(n-1)
 box=[z+I(['-.35','.35']) for z in center[:n]]+[z+I(['-1.2','1.2']) for z in center[n:]]
 enc=[z+I([0,1])*h*f for z,f in zip(center,base.field(box,u))]
 assert all(z.a>w.a and z.b<w.b for z,w in zip(enc,box)),tick
 rr=(iv.exp(mu*h)*r).b;ph=[z+I([-1,1])*rr for z in enc[:n]];vel=[z+I([-1,1])*rr/iv.sqrt(beta) for z in enc[n:]]
 rad=rho(t).b;angles=[rad*iv.sqrt(w) for w in weights];phwide=[z+I([-1,1])*a for z,a in zip(ph,angles)]
 vmax=max(vmax,max((abs(z).b+rad*iv.sqrt(2+w)).b for z,w in zip(vel,weights)),max((rad*iv.sqrt(2+w)).b for w in weights))
 # Bound phase difference over each edge and zero bit, for coupling tolerances.
 dmax=max(dmax,max(abs(phwide[j+1]-phwide[j]).b for j in range(n-1)),max((angles[j+1]+angles[j]).b for j in range(n-1)))
 ml=min([iv.cos(z).a for z in phwide]+[iv.cos(p0+I([-1,1])*a).a for a in angles])
 rate=(-2+I('1.155')*(2-ml)).b;steps.append((tick+step,h,rate,rho(t2).a))
 co=base.coeff(center,u,order);rem=base.coeff(box,u,order+1)[-1]
 end=[sum((co[j][i]*h**j for j in range(order+1)),I(0))+rem[i]*h**(order+1) for i in range(2*n)]
 new=[z.mid for z in end];r=(iv.exp(mu*h)*r+norm0([z-c for z,c in zip(end,new)])).b;center=new;tick+=step;nsteps+=1
 if tick==96:pulse_end=center[0]+I([-1,1])*r
 if tick%1000==0:print('tick',tick,'r',r,flush=True)
p=[x+I([-1,1])*r for x in center[:n]];v=[x+I([-1,1])*r/iv.sqrt(beta) for x in center[n:]];res=norm1([x-q for x in p]+v);assert res<I('1e-5')
a=I('6.62607015e-34')/(4*iv.pi*I('1.602176634e-19'));kb=I('1.380649e-23');T=I('4.2');M=I(80);ratio=I('1.5');delta=I('.01');H=I(20)
margin=iv.pi-(rho(I(0)).b+rho(H).b+res)*iv.sqrt(weights[-1]);assert margin.a>0
read=(2*iv.exp(-margin**2/(2*I('.2')**2))).b
# For a bounded adapted force perturbation F (2-norm <= eps) and noise covariance <= 2 theta_max I,
# dQ <= (rate+eta) Q + 4*n theta_max + 2 eps^2/eta; g=8 theta_max.
def evaluate(Ic,eps,eta,noise,detail=False):
 th=kb*T/(a*Ic)*noise;g=8*th;w=ratio*g;d=4*n*th+(2*eps**2/eta if eta>0 else I(0));exponent=d/g
 A=I(0);B=I(0);AA=I(0);wins=[]
 for tick,h,rate,rr in steps:
  An=A+(rate+eta)*h;B=(B+h*iv.exp(-min(A.a,An.a))).b;AA=max(AA,An.b);A=An
  if tick%50==0:wins.append((tick,B,AA,rr));AA=A.b
 K=(iv.exp(A)*B).b;den=1-(1+delta)*g*K/w;assert den.a>0
 frac=((1+delta)*iv.exp(A)/den).b;assert frac<I(1)
 ret=(1+1/delta)*res**2/w-exponent*iv.ln(den)+frac*iv.ln(M);assert ret.b<iv.ln(M).a
 total=I(0);rows=[]
 for tick,bb,amax,rmin in wins:
  best=I(1)
  for j in range(1,51):
   ss=I(j)/50;scale=1+ss*g*bb/w
   lp=ss*iv.ln(M)+exponent*iv.ln(scale)-ss*rmin**2*iv.exp(-amax)/(w*scale)
   best=min(best,iv.exp(lp).b)
  total=(total+best).b
  if detail:rows.append({'end_s':tick/200,'p_upper':str(best),'B_upper':str(bb),'Amax_upper':str(amax),'radius_lower':str(rmin)})
 return {'Ic_A':str(Ic),'force_norm_eps':str(eps),'eta':str(eta),'noise_covariance_ratio':str(noise),'d_over_g':str(exponent),'moment_upper':str(iv.exp(ret).b),'tube_first_failure_upper':str(total),'readout_upper':str(read),'total_upper':str((total+read).b),'A_final':str(A),'K_upper':str(K),'window_bounds':rows},(total+read).b
results=[]
for ic,eps,eta,noise in [('.0017','0','0','1'),('.0017','.001','.01','1.01'),('.0017','.003','.02','1.01'),('.0017','.005','.025','1.01'),('.0017','.01','.035','1.01'),('.0015','0','0','1'),('.0013','0','0','1'),('.0011','0','0','1')]:
 try:
  row,prob=evaluate(*map(I,(ic,eps,eta,noise)),detail=(ic=='.0017' and eps=='.003'));results.append(row);print('eval',ic,eps,eta,noise,'p',prob,'ret',row['moment_upper'],flush=True)
 except AssertionError:results.append({'Ic_A':ic,'force_norm_eps':eps,'eta':eta,'noise_covariance_ratio':noise,'status':'moment recurrence not certified'})
Ic=I('.0017');vc=I('.000065');L=a/(k*Ic);R=vc/Ic;C=beta*a*Ic/vc**2;period=H*a/vc
Uend=beta/2*sum(z**2 for z in v)+sum(1-iv.cos(z) for z in p)+k/2*sum((p[j+1]-p[j])**2 for j in range(n-1))
work=a*Ic*(b*sum(z-p0 for z in p)+55*(pulse_end-p0));heat=work-a*Ic*(Uend-n*(1-iv.cos(p0)))
assert (vc*vmax).b<I('.002').a
out={'scope':'Four dynamic nonlinear junctions, reciprocal inductive loading, prescribed first-node source, classical SDE. First-failure mass, not uniform conditional BER. No PDK, quantum or hardware claim.','N':n,'steps':nsteps,'D':base.D,'inverse_diagonal':[str(Gi[i][i]) for i in range(n)],'normalized':{'bias':'.014','k':'3','beta':'.5','pulse':'55','duration':'.48','period':'20','rho':'max(.3,1.2 exp(-.15 max(0,s-5)))','M':80,'w_over_g':1.5},'nominal_return_Qnorm':str(res),'nominal_taylor_error':str(r),'phase_margin_rad':str(margin),'vmax_upper':str(vmax),'edge_phase_diff_upper':str(dmax),'results':results,'design':{'Ic_A':str(Ic),'Vc_V':str(vc),'R_ohm':str(R),'C_F':str(C),'L_H':str(L),'clock_Hz':str(1/period),'cycle_s':str(period),'input_A':str((55+b)*Ic),'Vpeak_V':str(vc*vmax),'heat_J':str(heat),'Carnot_heat_J':str(heat*300/T)}}
(Path(__file__).resolve().parents[1]/'data'/'r08_receiver_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print('DONE',flush=True)
