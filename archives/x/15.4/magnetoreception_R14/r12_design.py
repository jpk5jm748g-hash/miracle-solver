"""R12 reference design and reduced multiphysics simulation; SI units except spin rad/us.
Blueprint generated before simulation. All engineering input values are design assumptions.
No finite-element or SPICE claims; no measured prototype results.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, json, math, csv, sys, time
from scipy.constants import mu_0, h, c, e, k
from scipy.special import ellipk, ellipe
from scipy.linalg import expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from pathlib import Path
ROOT=Path(__file__).resolve().parent
R=np.array([.25,.28,.31]); pitch=.00065; wire=.0005; od=.00060; turns=100; sample=.010; imax=.5; supply=24.; rho=1.724e-8; alpha=.00393; Tamb=25.; Rth=5.; cCu=385.; density=8960.; sense=1.; lead=4.; rfR=.06
p0=.47; eta=.25; power=100e-9; qe=.65; wavelength=530e-9; rf=1e7; Cf=15.9e-12; amp_current_noise=5e-15; drift=1e-5
CO={'radii_m':R.tolist(),'turns_per_coil':turns,'pair_spacing_m':R.tolist(),'turn_grid':[10,10],'pitch_m':pitch,'copper_diameter_m':wire,'insulated_diameter_m':od,'sample_radius_m':sample,'max_current_A':imax,'supply_rails_V':[-supply,supply],'shunt_ohm':sense,'total_lead_length_per_pair_m':lead,'ambient_C':Tamb,'thermal_resistance_each_coil_K_W':Rth,'sample_optical_power_W':power,'optical_QE':qe,'readout_yield_gain_per_unit':eta,'TIA_Rf_ohm':rf,'TIA_Cf_F':Cf,'amp_input_current_noise_A_sqrtHz':amp_current_noise,'fractional_drift_per_ratio':drift,'RF_pair_radius_m':rfR,'RF_series_damping_ohm':1000,'status':'specified reference design, not component-qualified hardware'}

def blueprint():
 fig=plt.figure(figsize=(8.27,11.69));fig.text(.07,.955,'R12 | Geomagnetic spin-chemistry test bench',fontsize=16,weight='bold',color='#18364b');fig.text(.07,.925,'Reference engineering drawing  •  SI dimensions  •  not released for fabrication',fontsize=9)
 ax=fig.add_axes([.06,.56,.51,.33],projection='3d');t=np.linspace(0,2*np.pi,361);cols=['#1f759e','#bf7b30','#40836e']
 for axis,r,col in zip(range(3),R,cols):
  for sign in [-1,1]:
   v=np.zeros((3,len(t)));v[axis]=sign*r/2;i,j=[j for j in range(3) if j!=axis];v[i]=r*np.cos(t);v[j]=r*np.sin(t);ax.plot(*v,c=col,lw=2)
 ax.scatter([0],[0],[0],c='k',s=30);ax.set(xlabel='X (m)',ylabel='Y (m)',zlabel='Z (m)',xlim=(-.36,.36),ylim=(-.36,.36),zlim=(-.36,.36));ax.set_box_aspect([1]*3);ax.view_init(22,33)
 a=fig.add_axes([.59,.58,.34,.29]);a.axis('off');a.text(0,1,'Winding pack / section',weight='bold',fontsize=11);a.set_xlim(0,1);a.set_ylim(0,1)
 for i in range(10):
  for j in range(10):a.add_patch(plt.Circle((.16+i*.068,.23+j*.055),.025,fc='#c8894a',ec='#75481c',lw=.35))
 a.text(0,.13,'10 × 10 turns; 0.65 mm pitch\nØ 0.50 mm Cu; Ø 0.60 mm insulated\nRadii / spacing: 250 / 280 / 310 mm\nSample sphere: radius 10 mm',fontsize=8,va='top',linespacing=1.45)
 b=fig.add_axes([.07,.08,.86,.45]);b.set_xlim(0,1);b.set_ylim(0,1);b.axis('off')
 def box(x,y,w,hh,txt,color='#31647d'):
  b.add_patch(Rectangle((x,y),w,hh,ec=color,fc='#f3f7f9',lw=1.1));b.text(x+w/2,y+hh/2,txt,ha='center',va='center',fontsize=8)
 def arr(x,y,u,v):b.add_patch(FancyArrowPatch((x,y),(u,v),arrowstyle='-|>',mutation_scale=10,color='#4c626e',lw=1))
 b.text(0,.99,'Control, excitation and readout topology',weight='bold',fontsize=11,va='top')
 box(0,.76,.19,.15,'20-bit DAC\n3 independent axes');box(.265,.76,.20,.15,'PI current control\n±24 V power stage');box(.54,.76,.20,.15,'1 Ω Kelvin shunt\nDC coil pair');box(.81,.76,.19,.15,'3-axis reference\nfield probe');arr(.19,.835,.265,.835);arr(.465,.835,.54,.835);arr(.74,.835,.81,.835);arr(.64,.76,.36,.70);b.text(.37,.694,'sense feedback',fontsize=7)
 box(0,.47,.19,.15,'450 nm excitation\noptical reference');box(.265,.47,.20,.15,'Oriented protein\nnonmagnetic holder');box(.54,.47,.20,.15,'530 nm example\nPD + 10 MΩ TIA');box(.81,.47,.19,.15,'ADC / ratio\nABBA reversal');arr(.19,.545,.265,.545);arr(.465,.545,.54,.545);arr(.74,.545,.81,.545)
 box(0,.23,.19,.15,'RF source\nphase randomized');box(.265,.23,.20,.15,'1 kΩ series damping\n60 mm loop pair');arr(.19,.305,.265,.305);arr(.365,.38,.365,.47)
 box(.54,.23,.20,.15,'Fast optical port\nexternal digitizer');box(.81,.23,.19,.15,'Sham / dark /\nmutant control');arr(.46,.47,.64,.38)
 b.text(0,.13,'Gaussian: field/readout noise   |   T³: independent drive phases',fontsize=9);b.text(0,.07,'Möbius: axial reversal (Z₂)   |   Solid Torus: winding envelopes',fontsize=9);b.text(0,.005,'Conceptual circuit: amplifier stability, RF parasitics, lead routing and actual sensor calibration require qualification.',fontsize=7.5)
 fig.savefig(ROOT/'r12_blueprint.pdf');fig.savefig(ROOT/'r12_blueprint.svg');plt.close(fig)
 (ROOT/'r12_design_inputs.json').write_text(json.dumps(CO,indent=2)+'\n')

def loop(points,a,z):
 # Field of circular filament about local z, elliptic integral representation.
 x,y,Z=np.moveaxis(points,-1,0); zz=Z-z; rr=np.hypot(x,y); Q=(a+rr)**2+zz**2; P=(a-rr)**2+zz**2; m=4*a*rr/Q
 K=ellipk(m);E=ellipe(m);f=mu_0/(2*np.pi*np.sqrt(Q));Bz=f*(K+(a*a-rr*rr-zz*zz)/P*E);Br=np.zeros_like(rr);mask=rr>1e-12;Br[mask]=f[mask]*zz[mask]/rr[mask]*(-K[mask]+(a*a+rr[mask]**2+zz[mask]**2)/P[mask]*E[mask]);Bx=np.divide(Br*x,rr,out=np.zeros_like(rr),where=mask);By=np.divide(Br*y,rr,out=np.zeros_like(rr),where=mask);return np.stack([Bx,By,Bz],axis=-1)

def winding(r):
 off=(np.arange(10)-4.5)*pitch;return [(r+u,s*r/2+v) for s in [-1,1] for u in off for v in off]

def field(points,scale=None):
 out=[]
 for j,r in enumerate(R):
  ij=[i for i in range(3) if i!=j]+[j];p=np.asarray(points,dtype=float)[:,ij];a=np.zeros_like(p);f=1 if scale is None else scale[j]
  for radius,z in winding(r):a+=loop(p,radius*f,z*f)
  a=a[:,np.argsort(ij)];out.append(a)
 return np.stack(out,axis=-1)

def quadrature(p,r,z,n):
 # Independent periodic Biot-Savart trapezoid integration of one circle.
 t=np.arange(n)*2*np.pi/n;src=np.array([r*np.cos(t),r*np.sin(t),np.full(n,z)]).T;dl=np.array([-r*np.sin(t),r*np.cos(t),np.zeros(n)]).T*(2*np.pi/n);dr=np.asarray(p)[:,None,:]-src[None,:,:];return mu_0/(4*np.pi)*np.sum(np.cross(dl[None,:,:],dr)/np.linalg.norm(dr,axis=-1)[:,:,None]**3,axis=1)

def inductance(r):
 # Filament mutual inductance, thin-wire DC self term (uniform current).
 w=np.array(winding(r));a=w[:,0];z=w[:,1];aa=a[:,None];bb=a[None,:];dz=z[:,None]-z[None,:];m=4*aa*bb/((aa+bb)**2+dz**2);mask=~np.eye(len(a),dtype=bool);v=m[mask];M=np.zeros_like(m);M[mask]=mu_0*np.sqrt((aa*bb)[mask])*((2-v)*ellipk(v)-2*ellipe(v))/np.sqrt(v);M[np.diag_indices(len(a))]=mu_0*a*(np.log(8*a/(wire/2))-1.75);return M.sum()

def electrical(gain):
 records=[]
 # Lumped two-coil thermal model, identical pair coils; lead heat not attributed to coils.
 for r,g in zip(R,gain):
  length=sum(2*np.pi*a for a,z in winding(r));area=np.pi*wire**2/4;Rc=rho*length/(2*area);Rl=rho*lead/area;L=inductance(r);imax2=imax**2
  tRise=Rth*imax2*Rc*(1+alpha*(Tamb-20))/(1-Rth*imax2*Rc*alpha);Rhot=2*Rc*(1+alpha*(Tamb-20+tRise))+Rl*(1+alpha*(Tamb-20))+sense;C=length/2*area*density*cCu; tau=C*Rth/(1-Rth*imax2*Rc*alpha);P=imax2*(Rhot-sense);I130=130e-6/g
  # PI pole cancellation at nominal R,L; arbitrary RL robustness verified via corner steps.
  bw=100.;wc=2*np.pi*bw;kp=L*wc;Ramb=(2*Rc+Rl)*(1+alpha*(Tamb-20))+sense;ki=Ramb*wc;maxos=0;maxerr=0;maxv=0; worst_re=0; ts=np.linspace(0,.1,501)
  # small-signal 50 uT incremental step, ideal PI power stage with RL plant; voltage checked separately.
  step=50e-6/g
  for rr in [Ramb,Rhot]:
   for ll in [.7*L,1.3*L]:
    A=np.array([[-(rr+kp)/ll,ki/ll],[-1,0]]);bb=np.array([kp/ll,1.])*step;ss=-np.linalg.solve(A,bb);z=np.array([ss-expm(A*t)@ss for t in ts]);v=kp*(step-z[:,0])+ki*z[:,1];maxos=max(maxos,float(np.max(z[:,0]/step-1)));maxerr=max(maxerr,float(np.max(abs(z[ts>=.03,0]/step-1))));maxv=max(maxv,float(np.max(abs(v))));worst_re=max(worst_re,float(np.max(np.linalg.eigvals(A).real)))
  records.append(dict(radius_m=r,length_m=length+lead,resistance_20C_ohm=2*Rc+Rl,resistance_hot_plus_shunt_ohm=Rhot,L_H=L,full_current_temp_C=Tamb+tRise,thermal_tau_s=tau,full_current_copper_W=P,full_current_supply_V=imax*Rhot,required_130uT_A=I130,Kp_V_A=kp,Ki_V_As=ki,PI_max_overshoot=maxos,PI_30ms_error=maxerr,PI_50uT_step_max_V=maxv,PI_stable=bool(worst_re<=0),DAC_step_nT=g/(2**20-1)*1e9))
 return records

def simulate():
 t=time.time();xyz=np.linspace(-sample,sample,21);p=np.array(np.meshgrid(xyz,xyz,xyz,indexing='ij')).reshape(3,-1).T;p=p[np.linalg.norm(p,axis=1)<=sample+1e-15];M=field(p);G=field([[0,0,0]])[0];gain=np.diag(G);E=M@np.linalg.inv(G)-np.eye(3);err=np.linalg.norm(E,ord=2,axis=(1,2));axis_err=np.max(np.linalg.norm(E,axis=1),axis=0)
 # sampled bound: exact spectral norm of each grid-point 3x3 linear map, valid for any drive direction at sampled points.
 elec=electrical(gain);temp=np.array([x['full_current_temp_C']-Tamb for x in elec]);thermal_scale=1+20e-6*temp;hot=field([[0,0,0]],thermal_scale)[0];drift130=np.max(abs(np.diag(hot)/gain-1))*130e3
 probe=np.array([[.007,-.003,.004],[0,0,0],[.01,0,-.005]]);qerr=[]
 for r in R:
  for n in [128,256,512]:qerr.append(float(np.max(abs(loop(probe,r,r/2)-quadrature(probe,r,r/2,n)))))
 # RF center and sampled homogeneity; 1 turn per coil, nominal low-frequency filament calculation.
 rfM=loop(p,rfR,rfR/2)+loop(p,rfR,-rfR/2);rfG=(loop(np.zeros((1,3)),rfR,rfR/2)+loop(np.zeros((1,3)),rfR,-rfR/2))[0,2];rfdev=float(np.max(np.linalg.norm(rfM/rfG-np.array([0,0,1]),axis=1)))
 # optical electronics white-noise budget, two states / two independent detector channels
 I=e*qe*power*wavelength/(h*c);shot=math.sqrt(2*e*I);john=math.sqrt(4*k*300/rf);inoise=math.sqrt(shot**2+john**2+amp_current_noise**2);ratio_coeff=2*inoise/I # variance for 2 ratios: four independent channels; one-sided noise BW=1/(2*T)
 contrast=abs(json.load(open(ROOT/'r7_dual.json'))['contrast']);signal=eta*contrast;floor=math.sqrt(2)*drift;target_sigma=signal/5;Tmin=ratio_coeff**2/(2*(target_sigma**2-floor**2)) if target_sigma>floor else None
 # magnetic particle equilibrium polarization for stated 25 nm radius, assumed Ms.
 magmoment=4*np.pi/3*(25e-9)**3*4.8e5;x=magmoment*50e-6/(k*300);lang=1/np.tanh(x)-1/x
 out=dict(inputs=CO,grid_points=len(p),gains_T_A=gain.tolist(),center_matrix_T_A=G.tolist(),max_sampled_relative_operator_error=float(err.max()),max_sampled_axis_relative_error=axis_err.tolist(),max_sampled_nonuniformity_nT_at_130uT=float(err.max()*130e3),biot_savart_max_abs_T_A=max(qerr),biot_savart_checks=qerr,thermal_expansion_uncompensated_130uT_nT=float(drift130),electrical=elec,RF=dict(gain_T_A=rfG,current_A_at_100nT=100e-9/rfG,resistor_V_at_100nT=100e-9/rfG*1000,sampled_relative_nonuniformity=rfdev),optical=dict(photocurrent_A=I,TIA_V=I*rf,bandwidth_Hz=1/(2*np.pi*rf*Cf),shot_A_sqrtHz=shot,johnson_A_sqrtHz=john,combined_A_sqrtHz=inoise,reduced_spin_contrast=contrast,fractional_signal=signal,drift_floor_difference=floor,white_plus_drift_5sigma_seconds_per_state=Tmin,minimum_contrast_5sigma_drift_floor=5*floor/eta),magnetite=dict(moment_Am2=magmoment,mB_kT=x,langevin=lang),runtime_s=time.time()-t,python=sys.version,numpy=np.__version__)
 np.savetxt(ROOT/'r12_field_grid.csv',np.c_[p,err, np.linalg.norm(E,axis=1)],delimiter=',',header='x_m,y_m,z_m,operator_error,axis_x_error,axis_y_error,axis_z_error',comments='');(ROOT/'r12_design_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
 fig,axs=plt.subplots(1,2,figsize=(9,3.4));sel=np.abs(p[:,2])<1e-12;im=axs[0].scatter(p[sel,0]*1e3,p[sel,1]*1e3,c=err[sel]*130e3,s=15,cmap='viridis');fig.colorbar(im,ax=axs[0],label='field-error bound (nT)');axs[0].set(xlabel='x (mm)',ylabel='y (mm)',title='Midplane, 130 µT drive');axs[0].set_aspect('equal');tt=np.linspace(0,3600,200)
 for i,z in enumerate(elec):axs[1].plot(tt/60,Tamb+(z['full_current_temp_C']-Tamb)*(1-np.exp(-tt/z['thermal_tau_s'])),label='XYZ'[i])
 axs[1].set(xlabel='Time (min)',ylabel='Coil temperature (°C)',title='0.5 A, assumed thermal model');axs[1].legend();fig.tight_layout();fig.savefig(ROOT/'r12_design_results.pdf');plt.close(fig)
if __name__=='__main__':
 if '--blueprint' in sys.argv:blueprint()
 else:simulate()
