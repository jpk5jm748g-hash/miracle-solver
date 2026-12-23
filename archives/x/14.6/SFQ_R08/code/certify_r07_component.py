"""Outward interval certificate of killed-law periodic exponential moment.
No statistical samples. Matched shunt load, identical white-noise diffusion.
Uses prior R01 Taylor recurrence, exact decimal inputs, and mpmath.iv.
"""
from pathlib import Path
import json, math
from mpmath import iv
import certify as base
from fractions import Fraction as F
# Exact diagonal entries of (3I/2+kD)^-1 by principal minors.
Kq=F(46,25); a0=F(3,2)+Kq; a1=F(3,2)+2*Kq
det=a0*a0*a1-2*a0*Kq*Kq
invdiag=[(a0*a1-Kq*Kq)/det,a0*a0/det,(a0*a1-Kq*Kq)/det]
iv.dps=50; I=iv.mpf; b=I('.014'); k=I('1.84'); beta=I('.5'); base.b=b;base.k=k;base.beta=beta
p0=iv.atan2(b,iv.sqrt(1-b*b)); q=p0+2*iv.pi
mu=I('.733');assert ((iv.sqrt(1+4*beta)-1)/(2*beta)).b<mu.a
assert I('1.155').a>(2/iv.sqrt(3)).b
weights=[I(f.numerator)/I(f.denominator) for f in invdiag]
assert all(w.b<I('2')/3 for w in weights)
# Continuous shrinking radius; no discontinuous narrowing.
def rho(t):return max(I('.3'),I('1.2')*iv.exp(-I('.15')*max(I(0),t-I(5))))
def norm0(e):return iv.sqrt(sum(x**2 for x in e[:3])+k*sum((e[j+1]-e[j])**2 for j in range(2))+beta*sum(x**2 for x in e[3:])).b
def norm1(e):return iv.sqrt(I('1.5')*sum(x**2 for x in e[:3])+k*sum((e[j+1]-e[j])**2 for j in range(2))+beta*sum((e[j+3]+e[j])**2 for j in range(3))).b
center=[p0.mid]*3+[I(0)]*3;r=norm0([p0-c for c in center[:3]]+[I(0)]*3)
A=I(0);B=I(0);AA=I(0); wins=[];vmax=I(0);t=I(0); pulse_end=None
# Integer ticks of 0.005. Steps 0..1000 at .005; then .025, aligned on .25 windows.
Htick=4000; tick=0; order=12; cap_snapshot=None; window=50; nsteps=0
while tick<Htick:
 step=1 if tick<1000 else 5
 h=I(step)/200; t=I(tick)/200; t2=I(tick+step)/200
 u=[I('38.22') if tick<96 else I(0),I(0),I(0)]
 box=[z+I(['-.25','.25']) for z in center[:3]]+[z+I(['-.8','.8']) for z in center[3:]]
 enc=[z+I([0,1])*h*f for z,f in zip(center,base.field(box,u))]
 assert all(z.a>w.a and z.b<w.b for z,w in zip(enc,box)),tick
 rr=(iv.exp(mu*h)*r).b
 ph=[z+I([-1,1])*rr for z in enc[:3]];vel=[z+I([-1,1])*rr/iv.sqrt(beta) for z in enc[3:]]
 # ||phase||_infty <= sqrt(Q/1.5), ||velocity|| <= sqrt(2Q)+sqrt(Q/1.5).
 radius=rho(t).b
 vmax=max(vmax,max((abs(z).b+radius*iv.sqrt(2+w)).b for z,w in zip(vel,weights)))
 angles=[radius*iv.sqrt(w) for w in weights]
 ml=min([iv.cos(z+I([-1,1])*a).a for z,a in zip(ph,angles)]+[iv.cos(p0+I([-1,1])*a).a for a in angles])
 rate=(-2+I('1.155')*(2-ml)).b
 # a(t) exactly equal to the chosen upward-rounded constant on this interval.
 # B integral uses a simple conservative left/right rectangle (both signs allowed).
 Anew=A+rate*h;B=(B+h*iv.exp(-min(A.a,Anew.a))).b
 AA=max(AA,Anew.b); A=Anew
 co=base.coeff(center,u,order); rem=base.coeff(box,u,order+1)[-1]
 end=[sum((co[j][i]*h**j for j in range(order+1)),I(0))+rem[i]*h**(order+1) for i in range(6)]
 new=[z.mid for z in end];r=(iv.exp(mu*h)*r+norm0([z-c for z,c in zip(end,new)])).b;center=new
 tick+=step;nsteps+=1
 if tick==96:pulse_end=center[0]+I([-1,1])*r
 if tick%window==0:
  wins.append((tick,A,B,AA,rho(t2).a));AA=A.b
 if tick%1000==0: print('tick',tick,'nominal error',r,'A',A,flush=True)
# At end bound nominal closure in the new metric. Zero-input reference closes exactly.
p=[x+I([-1,1])*r for x in center[:3]];v=[x+I([-1,1])*r/iv.sqrt(beta) for x in center[3:]]
res=norm1([x-q for x in p]+v);assert res<I('1e-5')
K=(iv.exp(A)*B).b
alpha0=I('6.62607015e-34')/(4*iv.pi*I('1.602176634e-19'));kb=I('1.380649e-23');T=I('4.2')
# w0 = 1.5 g, M = 40; shift inflation 1.01. Exact initial equilibrium allowed.
# A surviving subprobability has integral exp(Q/w0) <= M. No conditioning by survival probability.
M=I(40); ratio=I('1.5'); delta=I('.01');vc=I('.00008'); H=I(Htick)/200
# Denominator and fractional initial moment exponent independent of Ic.
def evaluate(Ic,detail=False):
 g=8*kb*T/(alpha0*Ic);w=ratio*g
 den=1-(1+delta)*g*K/w;assert den.a>0
 frac=((1+delta)*iv.exp(A)/den).b;assert frac<I(1)
 logret=(1+1/delta)*res**2/w-I('1.5')*iv.ln(den)+frac*iv.ln(M)
 assert logret.b<iv.ln(M).a
 total=I(0); rows=[]
 for tick,aa,bb,amax,rmin in wins:
  # s in (0,1] ensures initial exponent no larger than 1/w.
  # Jensen/Holder for subprobabilities. Every window event stops at first exit.
  best=I(1);bs='clip'
  for j in range(1,51):
   s=I(j)/50;scale=1+s*g*bb/w
   lp=s*iv.ln(M)+I('1.5')*iv.ln(scale)-s*rmin**2*iv.exp(-amax)/(w*scale)
   prob=iv.exp(lp).b
   if prob<best:best=prob;bs=str(s)
  total=(total+best).b
  if detail:rows.append({'end_s':tick/200,'p_upper':str(best),'s':bs,'radius_lower':str(rmin),'Amax_upper':str(amax),'B_upper':str(bb)})
 return total,logret,frac,rows
# Decode flux difference using one output node, initial and terminal error envelopes.
margin=iv.pi-(rho(I(0)).b+rho(H).b+res)*iv.sqrt(weights[2]);assert margin.a>0
# Ideal readout with independent additive Gaussian flux noise in phase units <= .2 rad.
read=(2*iv.exp(-margin**2/(2*I('.2')**2))).b
# Evaluate original R06 scaling and candidate. Input energy is nominal complete-cycle source work.
rows=[]
for val in ['.001','.0012','.0013','.0014','.0015','.0016','.0017']:
 Ic=I(val);prob,ret,frac,ww=evaluate(Ic,val=='.0017');
 rec={'Ic_A':val,'tube_probability_upper':str(prob),'readout_noise_upper':str(read),'cycle_total_upper':str((prob+read).b),'returned_moment_upper':str(iv.exp(ret).b),'initial_exponent_fraction':str(frac)}
 rows.append(rec);print(rec,flush=True)
 if val=='.0017':chosen=(Ic,prob,ret,ww)
Ic,prob,ret,ww=chosen;assert (prob+read).b<I('1e-12').a
# Explicit matched load: 1/4 of total conductance and 1/5 of total capacitance.
L=alpha0/(k*Ic);R=vc/Ic;C=beta*alpha0*Ic/vc**2;period=H*alpha0/vc
Uend=beta/2*sum(z**2 for z in v)+sum(1-iv.cos(z) for z in p)+k/2*sum((p[j+1]-p[j])**2 for j in range(2))
work=alpha0*Ic*(b*sum(z-p0 for z in p)+I('38.22')*(pulse_end-p0));heat=work-alpha0*Ic*(Uend-3*(1-iv.cos(p0)))
out={'scope':'Classical white-noise matched passive load; survival-weighted per-cycle event bound, not uniform conditional BER or fabrication. Ideal Gaussian output voltage integration, no dynamic SFQ receiver.', 'steps':nsteps,'H':str(H),'rho_profile':'max(.3,1.2*exp(-.15*max(0,s-5)))','moment_M':40,'w0_over_g':1.5,'nominal_return_Qnorm':str(res),'A_final':str(A),'B_upper':str(B),'K_upper':str(K),'nominal_taylor_error':str(r),'decode_phase_margin_rad':str(margin),'results':rows,'selected':{'Ic_A':'.0017','R_total_ohm':str(R),'C_total_F':str(C),'L_H':str(L),'R_load_ohm':str(4*R),'R_intrinsic_ohm':str(4*R/3),'C_load_F':str(C/5),'C_intrinsic_F':str(4*C/5),'cycle_period_s':str(period),'clock_Hz':str(1/period),'nominal_cycle_heat_J':str(heat),'nominal_source_work_J':str(work),'Carnot_heat_contribution_J':str(heat*300/T),'success_tube_voltage_upper_V':str(vc*vmax),'input_peak_A':str((I('38.22')+b)*Ic)},'window_bounds':ww,'inverse_diagonal':[str(f) for f in invdiag]}
(Path(__file__).resolve().parents[1]/'data'/'r07_component_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS: killed-law recurrent loaded cycle',flush=True)
