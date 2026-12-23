"""R5 exact algebra/rational certificates, local ODE diagnostics and external-data audit.
No external circuit/Maxwell solver is invoked by this file.
"""
from fractions import Fraction as F
from pathlib import Path
import json, zipfile, io, platform
import numpy as np, scipy, sympy as S
from scipy.linalg import expm
from scipy.integrate import solve_ivp, quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle
ROOT=Path(__file__).resolve().parent
out={}
# All transverse modes: integer index enumerations are illustrations, analytic proof in manuscript.
low=F(13,36); second=F(25,36)
assert second/low==F(25,13)
ks=[]
for i in range(8):
 for j in range(8):
  for k in range(8):
   if sum(n>0 for n in (i,j,k))>=2:
    ks.append((F(i*i,4)+j*j+F(k*k,9),(i,j,k)))
ks.sort();assert ks[0]==(low,(1,0,1)) and ks[1]==(second,(1,0,2))
# Uniform inverse bound for all transverse higher blocks, plus longitudinal ones.
w2=F(25,39);r=F(1,2);R=F(183)
assert F(3,2)-F(5,8)/w2==F(21,40)
assert F(96)/F(21,40)<R
assert 16*w2>F(5,2)**2
assert F(2,3)>F(4,5)**2 and F(8)/F(3,10)**2<R
s,x,u=S.symbols('s x u')
assert S.expand((s**3+3*s*s+(u+8)*s/3+u).subs(s,x-1)-(x**3+(u-1)*(x+2)/3))==0
assert S.expand((s*s+3*s+S.Rational(8,3)).subs(s,x-1))==x*x+x+S.Rational(2,3)
# R4 control-chart proof with updated full-space bound.
eps=F(1,100000);delta=F(1,10**12);B=11*eps;Q=F(190)
lo=3-4*eps;hi=3+4*eps
assert F(1,3)-lo*lo/9+eps/3 < -F(1,2)
assert lo*(F(1,3)-lo*lo/27-eps/3)>eps
assert hi*(F(1,3)-hi*hi/27+eps/3)<-eps
assert eps+(hi*hi-9)/3<10*eps and -eps-F(1,3)+lo*lo/3>2
assert R/(1-R*B)<Q and R*(B+delta)<1
M=[6*r**(k+1)*Q*Q*delta/(1-Q*delta) for k in (1,2,3)]
eB=(M[1]+M[0])/2;eC=(M[2]+F(9,4)*M[0]+F(3,2)*M[1])/3
assert eB<eps and eC<eps
D=R*R*(B+delta)/(1-R*(B+delta));mb=4*eps/3+M[0]/3
assert r**3*D<F(1,2) and r*r*D<1 and r*D<2 and mb<2*eps
sqerr=r**3*D+2*mb*5+mb**2*3;assert sqerr<1
c0=299792458.;e0=8.8541878188e-12;er=4.;a0=.01
f=c0*np.sqrt(13)/(12*a0*np.sqrt(er));omega=2*np.pi*f;wp=2*np.sqrt(2)*omega;nu=3*np.sqrt(3)*omega
out['cuboid']={'mode_gap_ratio':str(second/low),'resolvent_bound':str(R),'degree_box_halfwidth':float(eps),'perturbation_limit':float(delta),'B_error_bound':float(eB),'C_error_bound':float(eC),'centered_square_error_bound':float(sqerr),'lengths_mm':[20,10,30],'undamped_frequency_Hz':f,'plasma_rad_s':wp,'collision_s_inv':nu,'pole_decay_s':1/(np.sqrt(3)*omega),'dc_conductivity_S_m':er*e0*wp**2/nu}
# Loaded RLC: exact rational coefficient matching.
A,Bb,Cc,W,P,Qq=S.symbols('a b c w p q', real=True)
mat=S.Matrix([[-A,-W,-P],[W,-Bb,0],[P,0,-Cc]])
assert S.expand((s*S.eye(3)-mat).det()-((s+A)*(s+Bb)*(s+Cc)+W**2*(s+Cc)+P**2*(s+Bb)))==0
q=S.Rational(7,4);b=S.Rational(1,8);a=S.Rational(1,64);c=S.Rational(351,64);p2=S.Rational(35937,4096);p=S.sqrt(p2);h=q+b
M0=mat.subs({A:a,Bb:b,Cc:c,W:1,P:p});N=M0+h*S.eye(3)
assert a-b==3*q-q**3 and c-b==q**3 and p2==3*q*q-(a-b)*(c-b)-1
assert S.expand((s*S.eye(3)-M0).det()-(s+h)**3)==0
assert N**3==S.zeros(3) and N**2!=S.zeros(3)
assert M0+M0.T==-2*S.diag(a,b,c)
assert S.simplify((s*S.eye(3)-M0).inv()[0,0]-(s+b)*(s+c)/(s+h)**3)==0
# Uniform circuit recalibration ranges (dimensionless after scaling by actual w).
ql=F(87,50);qh=F(44,25);al=F(-15,100);ah=F(-7,100);bl=F(1,10);bh=F(15,100)
fun=lambda q:3*q-q**3
assert fun(ql)>ah and fun(qh)<al and ql>1
p2lo=3*ql**2-ah*ql**3-1;p2hi=3*qh**2-al*qh**3-1
cl=bl+ql**3;ch=bh+qh**3
Llo=1/p2hi;Lhi=1/p2lo;Rlo=cl/p2hi;Rhi=ch/p2lo
assert F(109,1000)<Llo and Lhi<F(120,1000)
assert F(58,100)<Rlo and Rhi<F(67,100)
# Physical values of exact rational nominal design.
C=10e-9; L1=100e-6; w=1/np.sqrt(C*L1);L2=L1/float(p2);R1=float(b)*w*L1;R2=float(c)*w*L2;Rp=1/(float(a)*w*C)
An=np.array(M0,dtype=float);Nn=np.array(N,dtype=float);tt=np.linspace(0,8,801)
prop=np.array([expm(An*t)@np.array([1.,0.,0.]) for t in tt]);exact=np.array([np.exp(-float(h)*t)*(np.eye(3)+t*Nn+.5*t*t*Nn@Nn)[:,0] for t in tt]);
sol=solve_ivp(lambda t,v:An@v,[0,8],[1.,0.,0.],method='DOP853',rtol=1e-12,atol=1e-14,t_eval=tt).y.T
err=float(np.max(np.linalg.norm(prop-exact,axis=1)));err2=float(np.max(np.linalg.norm(sol-exact,axis=1)))
assert err<1e-12 and err2<1e-10
# Exact derivative energy; independent dissipated energy integral.
loss=quad(lambda t:2*np.dot(np.array([float(a),float(b),float(c)]), (expm(An*t)[:,0])**2),0,8,epsabs=1e-11)[0]
assert abs(loss+np.linalg.norm(exact[-1])**2-1)<1e-10
kB=1.380649e-23;temp=300.;rms=np.sqrt(kB*temp/C)
# Brownian/Johnson FDT certificate.
Dth=2*S.diag(a,b,c);assert M0+M0.T+Dth==S.zeros(3)
out['circuit']={'C_F':C,'L1_H':L1,'L2_H':L2,'R1_ohm':R1,'R2_total_ohm':R2,'Rp_ohm':Rp,'scale_rad_s':w,'triple_pole_s_inv':-float(h)*w,'initial_J':.5*C,'equilibrium_rms_V_300K':rms,'normalized_nilpotent_square_frobenius':float(S.sqrt(S.trace((N**2).T*N**2))),'expm_max_error':err,'DOP853_max_error':err2,'energy_balance_residual':float(abs(loss+np.linalg.norm(exact[-1])**2-1)),'retune_q_interval':[float(ql),float(qh)],'L2_over_L1_interval':[float(Llo),float(Lhi)],'R2_over_L1omega_interval':[float(Rlo),float(Rhi)],'cubic_numerator':str(S.expand((s+b)*(s+c))),'sample_decay_time_s':1/(float(h)*w)}
# Calibrated target netlist; prepared but not executed with ngspice on public runner.
(ROOT/'r5_target_ep3.cir').write_text(f'''R5 loaded passive EP3 circuit -- ideal linear components, calibrated nominal values\nC1 n 0 {C:.17g} ic=1\nRp n 0 {Rp:.17g}\nR1 n a {R1:.17g}\nL1 a 0 {L1:.17g} ic=0\nR2 n b {R2:.17g}\nL2 b 0 {L2:.17g} ic=0\n.options reltol=1e-10 abstol=1e-13 vntol=1e-11 method=gear maxord=2\n.control\nset wr_singlescale\nset numdgt=15\ntran 2n 8u 0 2n uic\nwrdata target_trace.dat v(n) i(L1) i(L2)\nquit\n.endc\n.end\n''')
# Exact nonuniform-loss two-mode global time-free optimum and independent ODE sample.
def optimal(a,b,G):
 k=(a+b)/2;d2=(a-b)**2/4-G**2
 if k==0:return np.pi/(2*G),1.
 if abs(d2)<1e-14:return 1/k,(G/(np.e*k))**2
 if d2>0:
  d=np.sqrt(d2);t=np.arctanh(d/k)/d;y=G*np.exp(-k*t)*np.sinh(d*t)/d
 else:
  d=np.sqrt(-d2);t=np.arctan2(d,k)/d;y=G*np.exp(-k*t)*np.sin(d*t)/d
 return t,y*y
rows=[]
for aa,bb in [(3.,1.),(1.,3.),(0.,1.),(1.,0.),(0.,0.)]:
 for gg in [.25,.5,1.,2.,4.,10.]:
  t,y=optimal(aa,bb,gg);A2=np.array([[-aa,-gg],[gg,-bb]]);z=expm(t*A2)[:,0]
  assert abs(z[1]**2-y)<2e-13
  if bb>0:
   angle=np.arctan(gg/bb);assert abs(np.arctan2(abs(z[1]),abs(z[0]))-angle)<2e-12
  rows.append({'a':aa,'b':bb,'G':gg,'t_star':float(t),'P_max':float(y),'pulse_cost_G2T':float(gg*gg*t)})
out['switching']=rows
assert abs(optimal(3,1,1)[1]-1/(4*np.e**2))<1e-15
# Audit actual external benchmark data, not a target-design solver run.
with zipfile.ZipFile(ROOT/'r5_github_raw.zip') as z:
 assert z.testzip() is None
 published=json.loads(z.read('result.json'));vals=[]
 c_,l1,l2,r1,r2,rp=22e-9,220e-6,47e-6,15.,75.,10000.
 A_=np.array([[-1/(rp*c_),-1/c_,-1/c_],[1/l1,-r1/l1,0],[1/l2,0,-r2/l2]])
 weights=np.sqrt([c_,l1,l2])
 # Independent modal eigendecomposition instead of external expm loop (simple poles).
 eig,V=np.linalg.eig(A_);coeff=np.linalg.solve(V,[1.,0.,0.]);assert np.max(eig.real)<0
 for row in published:
  tag=str(int(row['max_step_s']*1e9));data=np.loadtxt(io.BytesIO(z.read('trace_'+tag+'.dat')));ref=np.real((np.exp(data[:,0,None]*eig)*coeff)@V.T)
  err_=float(np.max(np.linalg.norm((data[:,1:]-ref)*weights,axis=1))/np.sqrt(c_));assert abs(err_-row['relative_energy_norm_error'])<1e-10
  vals.append({**row,'independent_error':err_,'difference':abs(err_-row['relative_energy_norm_error'])})
out['external_generic_audit']=vals
out['environment']={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'sympy':S.__version__}
# Publication figures: target transient, exact switching curve, and blueprint.
plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.2,'pdf.fonttype':42})
fig,axs=plt.subplots(1,2,figsize=(9,3.35),layout='constrained')
axs[0].plot(tt,exact[:,0],label='node voltage / V0');axs[0].plot(tt,exact[:,1],label='inductor 1 (energy norm)');axs[0].plot(tt,exact[:,2],label='inductor 2 (energy norm)');axs[0].set(xlabel='Time (microseconds)',ylabel='Normalized coordinate',title='Loaded circuit EP3 transient');axs[0].legend(fontsize=7.5)
axs[1].plot(tt,np.sum(exact**2,axis=1),label='stored energy / E0');axs[1].plot(tt,1-np.sum(exact**2,axis=1),label='dissipated energy / E0');axs[1].set(xlabel='Time (microseconds)',ylabel='Fraction',title='Exact passive energy ledger');axs[1].legend(fontsize=8)
fig.savefig(ROOT/'r5_circuit_transient.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(7,3.5),layout='constrained');gs=np.geomspace(.08,30,400);ps=[optimal(3,1,g)[1] for g in gs];ax.semilogx(gs,ps);ax.axvline(1,ls='--',c='0.4',label='EP2');ax.scatter([1],[optimal(3,1,1)[1]],c='black');ax.set(xlabel=r'Coupling cap $G/\gamma$',ylabel='Maximum delivered fraction',title=r'Exact time-free transfer optimum, losses $3\gamma,\gamma$',ylim=(0,1.02));ax.legend();fig.savefig(ROOT/'r5_switching.pdf');plt.close(fig)
# Precise circuit schematic with independent calibration controls.
fig,ax=plt.subplots(figsize=(9,4.2),layout='constrained');ax.set(xlim=(-.5,10.6),ylim=(-.55,4.8),aspect='equal');ax.axis('off')
def line(x1,y1,x2,y2,**kw):ax.plot([x1,x2],[y1,y2],color='#1b2733',lw=1.7,**kw)
def resistor(x,y1,y2):
 line(x,y1,x,(y1+y2)/2+.38);line(x,(y1+y2)/2-.38,x,y2);ax.add_patch(Rectangle((x-.13,(y1+y2)/2-.38),.26,.76,fill=False,edgecolor='#1b2733',lw=1.5))
def coil(x,y1,y2):
 y=(y1+y2)/2;line(x,y1,x,y+.48);line(x,y-.48,x,y2)
 for k in range(4):
  a_=np.linspace(0,np.pi,35);ax.plot(x+.18*np.sin(a_),y+.48-(k*.24+.24*a_/np.pi),color='#1b2733',lw=1.5)
line(.5,4,9.4,4);line(.5,.5,9.4,.5);ax.text(5,4.19,'Node v(t) / high-impedance voltage monitor',ha='center',weight='bold',fontsize=10)
for xx in [1,3.2,5.6,8.2]:
 for yy in [4,.5]:ax.add_patch(Circle((xx,yy),.045,color='#1b2733'))
line(1,4,1,2.8);line(1,2.8,1,2.35);line(.68,2.35,1.32,2.35);line(.68,2.15,1.32,2.15);line(1,2.15,1,.5);ax.text(1.23,2.55,'C = 10 nF\nV0 = 1 V',va='center',fontsize=9)
resistor(3.2,4,.5);ax.text(3.42,2.25,'Rp = 6.4 kΩ\n(total shunt)',va='center',fontsize=9)
resistor(5.6,4,2.2);coil(5.6,2.2,.5);ax.text(5.83,3.05,'R1 = 12.5 Ω\n(total series)',va='center',fontsize=9);ax.text(5.83,1.25,'L1 = 100 µH',va='center',fontsize=9)
resistor(8.2,4,2.2);coil(8.2,2.2,.5);ax.text(8.43,3.05,f'R2 = {R2:.5f} Ω\n(trim; total)',va='center',fontsize=9);ax.text(8.43,1.25,f'L2 = {L2*1e6:.5f} µH\n(trim)',va='center',fontsize=9)
ax.text(5,-.04,'Reference ground; isolate precharge source before ring-down. Measure effective R, L, C and trim R2/L2.',ha='center',fontsize=8.1);fig.savefig(ROOT/'r5_circuit_blueprint.pdf');plt.close(fig)
# Exact mode field in cuboid (one normalized component); no claim of numerical Maxwell solver.
fig,ax=plt.subplots(figsize=(6.2,3.5),layout='constrained');xx=np.linspace(0,20,201);zz=np.linspace(0,30,201);E=np.sin(np.pi*zz[:,None]/30)*np.sin(np.pi*xx[None,:]/20);im=ax.imshow(E,extent=[0,20,0,30],origin='lower',aspect='equal',cmap='viridis');ax.set(xlabel='x (mm)',ylabel='z (mm)',title='PEC cuboid exact lowest E_y mode (uniform in y)');fig.colorbar(im,ax=ax,label='E_y / peak');fig.savefig(ROOT/'r5_cuboid_mode.pdf');plt.close(fig)
(ROOT/'r5_results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2));print('R5 EXACT AND NUMERICAL CHECKS PASS')
