"""APMM V10 design calculations: sampled field/trajectories, Markov process, circuit and heat ledger."""
from pathlib import Path
import json, csv, math, itertools
import numpy as np
from scipy.constants import e, atomic_mass as amu, k as kb, pi
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
from scipy.interpolate import RegularGridInterpolator
from numba import njit
P=Path(__file__).resolve().parents[1]
F=30e6; O=2*pi*F; VR=100.; VD=5.; TC=15.; pitch=20e-3
masses={'H+':1.007276466621,'H2+':2.015101,'H3+':3.022926}
field=np.load(P/'data/v10_field.npz'); x=field['x_mm']; z=field['z_mm']; rf=field['rf']; dc=field['dc']; h=x[1]
# Derivatives in V/mm per volt drive. Symmetry boundary derivatives vanish.
def grad(u):
    g=np.array(np.gradient(u,h,edge_order=2))
    g[0,0,:,:]=0;g[1,:,0,:]=0;g[2,:,:,0]=0
    return g
rg=grad(rf); dg=grad(dc)
rows=json.loads((P/'data/v10_field.json').read_text()); last=rows[-1]
def floquet(q,a):
    def rhs(t,y):return (np.array([[0,1],[-(a-2*q*np.cos(2*t)),0]])@y.reshape(2,2)).ravel()
    r=solve_ivp(rhs,[0,pi],np.eye(2).ravel(),rtol=2e-11,atol=2e-13,method='DOP853'); M=r.y[:,-1].reshape(2,2)
    tr=float(np.trace(M)); return tr,float(np.linalg.det(M)),F/(2*pi)*math.acos(np.clip(tr/2,-1,1)) if abs(tr)<2 else None
trap={}
for name,mu in masses.items():
    m=mu*amu; cr=last['rf_curvature_per_mm2']*1e6; cz=last['dc_axial_curvature_per_mm2']*1e6
    q=2*e*VR*cr/(m*O**2); wz=math.sqrt(e*VD*cz/m); a=-2*wz**2/O**2
    tr,det,fr=floquet(q,a)
    samples=[]
    for row,vr,vd,ff in itertools.product(rows,[.98,1.02],[.95,1.05],[.995,1.005]):
        oo=O*ff; qq=2*e*VR*vr*row['rf_curvature_per_mm2']*1e6/(m*oo**2); aa=-2*e*VD*vd*row['dc_axial_curvature_per_mm2']*1e6/(m*oo**2)
        samples.append(floquet(qq,aa)[0])
    # Sample pseudopotential on cylinder r<=.5mm, |z|<=2.5mm.
    gp=RegularGridInterpolator((x,x,z),np.sum(rg**2,axis=0)*1e6); dp=RegularGridInterpolator((x,x,z),dc)
    th=np.linspace(0,pi/2,101); zz=np.linspace(0,2.5,101); TH,Z=np.meshgrid(th,zz)
    rr,tt=np.meshgrid(np.linspace(0,.5,51),th)
    pts=np.vstack([np.c_[.5*np.cos(TH.ravel()),.5*np.sin(TH.ravel()),Z.ravel()],np.c_[rr.ravel()*np.cos(tt.ravel()),rr.ravel()*np.sin(tt.ravel()),np.full(rr.size,2.5)]])
    val=e*VR**2*gp(pts)/(4*m*O**2)+VD*(dp(pts)-dc[0,0,0]); n=TH.size
    trap[name]=dict(q=q,a=a,axial_Hz=wz/(2*pi),floquet_trace=tr,det=det,radial_Hz=fr,sampled_trace_min=min(samples),sampled_trace_max=max(samples),sampled_radial_boundary_eV=float(val[:n].min()),sampled_axial_boundary_eV=float(val[n:].min()),sampled_pseudopotential_boundary_eV=float(val.min()),thermal_rms_radial_m=math.sqrt(kb*TC/(m*(2*pi*fr)**2)) if fr else None)
@njit
def evalgrad(g, p, h):
    a=np.abs(p)/h; i=np.floor(a).astype(np.int64); t=a-i; v=np.zeros(3)
    for j in range(3):
        for u in range(2):
            for w in range(2):
                for s in range(2):
                    v[j]+=g[j,i[0]+u,i[1]+w,i[2]+s]*(t[0] if u else 1-t[0])*(t[1] if w else 1-t[1])*(t[2] if s else 1-t[2])
        if p[j]<0:v[j]*=-1
    return v
@njit
def accel(p,t,coef,rg,dg,h):
    return -coef*(100*np.cos(t)*evalgrad(rg,p,h)+5*evalgrad(dg,p,h))
@njit
def trajectory(p0,v0,ph,coef,rg,dg,h,nper,nstep):
    p=p0.copy();v=v0.copy(); dt=2*np.pi/nstep;t=ph
    mr=np.hypot(p[0],p[1]); mz=abs(p[2]); n=0
    a=accel(p,t,coef,rg,dg,h)
    for i in range(nper*nstep):
        p+=dt*v+.5*dt*dt*a;t+=dt
        r=np.hypot(p[0],p[1]);mr=max(mr,r);mz=max(mz,abs(p[2]))
        if r>=.6 or abs(p[2])>=2.5:return mr,mz,False
        b=accel(p,t,coef,rg,dg,h);v+=.5*dt*(a+b);a=b
    return mr,mz,True
rng=np.random.default_rng(20261207); N=64
pos=rng.uniform(-.025,.025,(N,3));unit=rng.normal(size=(N,3));unit/=np.linalg.norm(unit,axis=1)[:,None];phase=rng.uniform(0,2*pi,N)
trajs=[]
for name,energy in [('H2+',.02),('H3+',.425)]:
    m=masses[name]*amu; speed=np.sqrt(2*e*energy/m); vel=unit*speed*1000/O;coef=e*1e6/(m*O**2)
    for step in [96,192]:
        v=[trajectory(pos[i],vel[i],phase[i],coef,rg,dg,h,200,step) for i in range(N)]
        trajs.append(dict(ion=name,initial_kinetic_eV=energy,steps_per_rf_period=step,periods=200,trials=N,inside_count=sum(t[2] for t in v),max_radial_mm=max(t[0] for t in v),max_abs_z_mm=max(t[1] for t in v)))
# Sequential rate model; columns are probability source states A (H2+), B (hot H3+), G, W (wrong spin), L.
# k in m^3/s, densities m^-3; rates other than capture coefficient are explicitly synthetic.
def generator(r,loss_a,cool,para,loss_b,spin_wp,spin_pw,loss_g):
    G=np.zeros((5,5))
    for i,j,k in [(0,1,r),(0,4,loss_a),(1,2,cool*para),(1,3,cool*(1-para)),(1,4,loss_b),(3,2,spin_wp),(2,3,spin_pw),(2,4,loss_g),(3,4,loss_g)]:G[j,i]+=k;G[i,i]-=k
    return G
params=dict(k=2.0e-15,n_h2=1e17,loss_a=.1,cool=172.572,para=.75,loss_b=.2,spin_wp=4.,spin_pw=.08,loss_g=.05)
def propagate(t,pa=params):
    G=generator(pa['k']*pa['n_h2'],*[pa[k] for k in ('loss_a','cool','para','loss_b','spin_wp','spin_pw','loss_g')]);return expm(G*t)[:,0]
# Rate-only process estimates; not state-resolved kinetics. 20ms handling overhead, no accepted product detector yet.
overhead=.020
opt=minimize_scalar(lambda t:-propagate(t)[2]/(t+overhead),bounds=(.001,2),method='bounded',options={'xatol':1e-13})
maxyield=minimize_scalar(lambda t:-propagate(t)[2],bounds=(.001,2),method='bounded',options={'xatol':1e-13})
rate_rows=[]
for t in [.005,.01,.02,.05,.1,.2,.5,1.,float(opt.x),float(maxyield.x)]:
    p=propagate(t);rate_rows.append(dict(t_s=t,prob=p.tolist(),h3_total=float(sum(p[1:4])),target_rate_Hz=float(p[2]/(t+overhead)),norm_error=abs(sum(p)-1)))
# sensitivity over deliberately broad synthetic parameter values; corners are not guaranteed extrema.
sens=[]
for r,cool,para,loss,wp,pw in itertools.product([1.5e-15,2.5e-15],[50.,250.],[.5,.9],[.05,.5],[1.,10.],[.01,.2]):
    p=params|dict(k=r,cool=cool,para=para,loss_b=loss,spin_wp=wp,spin_pw=pw,loss_g=loss/4)
    v=propagate(float(opt.x),p);sens.append(float(v[2]))
# RF differential tank, selected engineering assumptions.
C=30e-12;Q=80.;L=1/(O**2*C);Irms=O*C*VR/math.sqrt(2); P_rf=O*C*VR**2/(2*Q);Rser=O*L/Q
rf_circuit=dict(C_diff_F=C,L_H=L,Q=Q,Rseries_ohm=Rser,Irms_A=Irms,loss_W=P_rf,bandwidth_Hz=F/Q,amplitude_time_constant_s=2*Q/O,per_node_peak_V=VR/2,RF_coupler_F=1e-9,node_cap_F=5e-12,bias_R_ohm=1e6,bias_RC_s=1e6*(5e-12+1e-9),cold_RF_resistance_ohm=.5,cold_RF_capacitance_F=5e-12,cold_RF_loss_W=(O*5e-12*VR/math.sqrt(2))**2*.5)
# Vacuum gas budget at the cold stage, not actual pressure calibration.
S=.005; n_he=6e18; n_h2=1e17
# conservative thermal loads incl. all gas enthalpy assuming warm gas, engineering budgets for hardware.
gas={g:dict(n_m3=n,p_Pa=n*kb*TC,throughput_Pa_m3_s=n*kb*TC*S,molecules_s=n*S,enthalpy_W=n*S*cp*kb*(300-TC)) for g,n,cp in [('H2',n_h2,3.5),('He',n_he,2.5)]}
heat={'wiring_W':.020,'radiation_W':.010,'supports_W':.015,'laser_W':.005,'RF_cold_W':rf_circuit['cold_RF_loss_W'],'gas_W':sum(v['enthalpy_W'] for v in gas.values())}
heat_total=sum(heat.values()); COP=0.02 # illustrative actual COP, not Carnot
warm={'RF_tank_W':P_rf,'cryocooler_W':heat_total/COP,'vacuum_pumps_W':30.,'source_W':5.,'lasers_W':10.,'controls_W':5.}
Ptotal=sum(warm.values()); rate=float(-opt.fun)
# Shared warm services vs local per-cell RF+cold: explicit scenario, not feasibility claim.
scaling=[]
for n in [1,16,64,1024]:
    power=n*(P_rf+heat_total/COP)+50.; target_rate=n*rate
    scaling.append(dict(cells=n,area_m2=n*pitch**2,target_state_arrivals_s=target_rate,wall_power_W=power,wall_energy_per_target_arrival_J=power/target_rate))
# Destructive sample confidence; zero failures and random independent representative assays.
confidence={str(eps):math.ceil(math.log(.05)/math.log1p(-eps)) for eps in [.01,.001,1e-6,1e-12]}
# simple ideal TOF: 0.5m drift, 100 V acceleration; no field/fringe/source spread.
TOF={s:.5*math.sqrt(mu*amu/(2*e*100)) for s,mu in masses.items()}
results=dict(parameters=dict(f_Hz=F,V_diff_peak=VR,V_end=VD,T_K=TC,r0_mm=.75,pitch_mm=20),trap=trap,trajectories=trajs,rate_params=params,rate_cases=rate_rows,rate_optimal_time_s=float(opt.x),rate_optimal_target_s=rate,max_yield_time_s=float(maxyield.x),max_target_probability=float(-maxyield.fun),sensitivity_at_rate_optimum=[min(sens),max(sens)],rf=rf_circuit,gas=gas,cold_heat=heat,cold_heat_W=heat_total,COP_assumed=COP,carnot_COP=TC/(300-TC),warm_power=warm,warm_power_W=Ptotal,wall_energy_per_target_arrival_J=Ptotal/rate,scaling=scaling,zero_failure_sample_count_95=confidence,tof_s=TOF)
(P/'data/v10_system.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
