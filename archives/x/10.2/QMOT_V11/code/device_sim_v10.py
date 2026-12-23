"""V10 self-contained reduced-order device screening and fixed-design certificate.
All frequency/rate values in the optimization are angular rates divided by
2*pi and expressed in MHz. Inputs are not experimentally calibrated.
"""
from pathlib import Path
import json, math, itertools, platform
import numpy as np
from scipy.optimize import differential_evolution, minimize
from scipy.constants import h,c,k,epsilon_0
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parents[1]; d=json.loads((ROOT/'data/design_v10.json').read_text()); p=d['operation']; g=d['geometry_um']; field=json.loads((ROOT/'data/fields_v10.json').read_text()); fm=p['f_m_Hz']; fo=c/p['lambda_o_m']; fp=fo-fm; W=p['band_Hz']/2e6; nu=p['noise_cap_input']; nmax=.1; T0=p['bath_K']; Tlim=p['T_limit_K']; Pmax=p['cold_budget_W']; DT4=Tlim**4-T0**4
R4=1/(p['thermal_area_m2']*p['B_W_m2_K4'])+4*(g['oxide_bottom']*1e-6/p['k_oxide_T3_W_m_K4']+g['LN_thickness']*1e-6/p['k_LN_T3_W_m_K4'])/p['thermal_area_m2']
scalarg=field['electrostatic'][-1]['scalar_g0_Hz']
scenarios=[('literature_proxy',1000,1e5,1e7,1e7,R4),('scalar_overlap_candidate',scalarg,1e5,1e7,1e7,R4),('field_heat_candidate',scalarg,1e5,1e7,1e7,field['thermal'][-1]['R4_K4_W']),('low_loss_target',scalarg,1e5,1e9,1e9,R4),('upgraded_thermal_target',scalarg,1e5,1e9,1e9,900.),('stretch_coupling_target',30000,1e5,1e9,1e9,900.)]

# Direct two-mode scattering; all ports included in commutator check.
def scattering(em,eo,im,io,j,w,dm=0.,do=0.):
    K=np.array([[math.sqrt(2*em),math.sqrt(2*im),0.,0.],[0.,0.,math.sqrt(2*eo),math.sqrt(2*io)]])
    A=np.array([[em+im-1j*(w-dm),1j*j],[1j*j,eo+io-1j*(w-do)]])
    return np.eye(4)-K.T@np.linalg.solve(A,K)
def band(em,eo,im,io,j):
    a=em+im;b=eo+io;D0=(a*b+j*j)**2;DW=(a*b+j*j-W*W)**2+W*W*(a+b)**2
    return 4*em*eo*j*j/max(D0,DW)
def center(em,eo,im,io,j):return 4*em*eo*j*j/((em+im)*(eo+io)+j*j)**2

def capupper(im,io,j):
    C=j*j/(im*io);return C/(math.sqrt(1+C)+1)**2

def rail(eta,N,d=2):
    G=1+N;t=eta/G;D=t+d*(1-t)*N;q=D/G**(d+1);v=t/D if D else 0.;Fent=q*(v+(1-v)/d**2)
    pp=[v+(1-v)/d**2]+[(1-v)/d**2]*(d*d-1);ent=-sum(x*math.log2(x) for x in pp if x>0)
    return {'success':q,'visibility':v,'unconditional_Bell_F':Fent,'IC_lower_qubits_per_pair':max(0.,(2*q-1)*math.log2(d)-q*ent),'antidegradable':bool(eta-N<=G**(d+1)/2)}

# Exact fixed-box lower bound after rounding endpoints outward. Denominator is
# convex separately in a,b,j^2,x,y. Independent x,y rectangle includes the band.
# Separately convex reciprocal efficiency: for fixed other variables,
# (quadratic positive numerator)/(one positive variable) is A z+B+C/z.
# Therefore all independent rate and detuning variations attain maxima at
# corners, leaving only a quartic maximization over common detuning w.
CORN=np.array(list(itertools.product([.95,1.05],[.95,1.05],[.9,1.1],[.9,1.1],[.9**3*.95,1.1**3*1.05])))
GRID=np.linspace(0,W,81)
def robust(em,eo,im,io,j2):
    ee,ff,ii,oo,yy=(CORN*np.array([em,eo,im,io,j2])).T;a=ee+ii;b=ff+oo;den=4*ee*ff*yy
    # equal-sign detunings, same w shift; polynomial convex in w^2
    equal=np.maximum((a*b+yy)**2,(a*b+yy-(W+.5)**2)**2+(W+.5)**2*(a+b)**2)/den
    # opposite detunings: maximize over absolute w; sign chooses positive linear term
    v=a*b+yy+.25;C=v*v+.25*(a-b)**2;B=(a+b)**2-2*v;L=np.abs((a+b)*(a-b))
    val=(GRID[None,:]**4+B[:,None]*GRID[None,:]**2+L[:,None]*GRID[None,:]+C[:,None])/den[:,None]
    # interpolation bound on maximum: M2 h^2/8
    err=np.maximum(abs(2*B),abs(12*W**2+2*B))*(GRID[1]-GRID[0])**2/(8*den)
    return 1/max(equal.max(),(val.max(axis=1)+err).max())

def rational_box(em,eo,im,io,j2):
    em,eo,im,io,j2=map(lambda x:F(str(x)),[em,eo,im,io,j2]);r=F;Wq=r(5);delta=r('0.5');step=Wq/256
    largest=r(0)
    for emr,eor,imr,ior,y in itertools.product([r('.95')*em,r('1.05')*em],[r('.95')*eo,r('1.05')*eo],[r('.9')*im,r('1.1')*im],[r('.9')*io,r('1.1')*io],[r('.9')**3*r('.95')*j2,r('1.1')**3*r('1.05')*j2]):
      a=emr+imr;b=eor+ior;den=4*emr*eor*y;ab=a*b+y;x=Wq+delta
      equal=max(ab**2,(ab-x*x)**2+x*x*(a+b)**2)/den
      v=ab+delta**2;C=v*v+delta**2*(a-b)**2;B=(a+b)**2-2*v;L=2*delta*abs((a+b)*(a-b))
      vals=[]
      for t in range(257):
        z=t*step;vals.append(z**4+B*z**2+L*z+C)
      err=max(abs(2*B),abs(12*Wq**2+2*B))*step**2/8
      largest=max(largest,equal,(max(vals)+err)/den)
    lo=1/largest;noise=r('0.1')*r('1.1')*im/(r('0.95')*em)
    return {'eta_lower':float(lo),'eta_lower_fraction':str(lo),'noise_upper':float(noise),'noise_upper_fraction':str(noise),'J2_nominal_MHz2':str(j2),'rate_corner_count':32,'opposite_detuning_grid_cells':256,'scope':'exact rational certificate for decimal nominal rates and stated tolerance box'}

def run(s):
    name,g0,Qm,Qo,Qp,Rth=s;im=fm/(2*Qm)/1e6;io=fo/(2*Qo)/1e6;kp=2*math.pi*fp/Qp;power_per_photon=h*fp*kp
    # Robust heat constraint: +10% R4 and +5% absorbed power.
    Pcap=min(Pmax/1.05,DT4/(1.05*1.10*Rth),p['max_source_pump_W']*p['pump_line_transmission']/1.05);Jcap=g0*math.sqrt(Pcap/power_per_photon)/1e6
    em_min=1.1*im*nmax/(.95*nu)
    def unpack(z):return em_min+math.exp(z[0]),math.exp(z[1]),math.exp(z[2])
    def cost(z):
        em,eo,f=unpack(z);return -robust(em,eo,im,io,Jcap*Jcap*f)
    sol=differential_evolution(cost,[(-18,9),(-15,9),(-12,0)],seed=731,popsize=10,maxiter=250,tol=1e-9,polish=True)
    em,eo,f=unpack(sol.x);P=Pcap*f;j=Jcap*math.sqrt(f);j2=j*j
    # use decimal-rounded rate targets, e_m upward if needed for noise certificate
    em=max(em,em_min*(1+1e-9)); cert=rational_box(em,eo,im,io,j2);assert cert['noise_upper']<=nu+1e-12
    T=(T0**4+P*Rth)**.25;n=1/math.expm1(h*fm/(k*T));Nadd=n*im/em;eta0=center(em,eo,im,io,j);etab=band(em,eo,im,io,j)
    resid=0.; samples=[]
    for w in np.linspace(-W,W,1001):
        S=scattering(em,eo,im,io,j,w);resid=max(resid,float(np.linalg.norm(S@S.conj().T-np.eye(4),ord=2)));eta=abs(S[2,0])**2;N=n*abs(S[2,1])**2;samples.append((float(w),float(eta),float(N)))
    assert resid<1e-10 and abs(min(v[1] for v in samples)-etab)<1e-10
    assert max(abs(v[2]/v[1]-Nadd) for v in samples)<1e-10
    # Fixed design tolerance sample, not fabrication yield.
    rng=np.random.default_rng(731);mns=[];maxNs=[]
    for _ in range(2000):
      emr=em*rng.uniform(.95,1.05);eor=eo*rng.uniform(.95,1.05);imr=im*rng.uniform(.9,1.1);ior=io*rng.uniform(.9,1.1);Pr=P*rng.uniform(.95,1.05);Qr=Qp*rng.uniform(.9,1.1);gr=g0*rng.uniform(.9,1.1);jr=gr*math.sqrt(Pr/(h*fp*2*math.pi*fp/Qr))/1e6;Tr=(T0**4+Pr*Rth*rng.uniform(.9,1.1))**.25;nr=1/math.expm1(h*fm/(k*Tr));dm,do=rng.uniform(-.5,.5,2)
      # true continuous band min: quartic denominator, all stationary points
      a=emr+imr;b=eor+ior;A=np.poly1d([-1,dm+do,a*b+jr*jr-dm*do]);B=np.poly1d([-(a+b),a*do+b*dm]);poly=A*A+B*B
      cand=[-W,W]+[float(x.real) for x in np.roots(np.polyder(poly)) if abs(x.imag)<1e-7 and -W<x.real<W];eta=4*emr*eor*jr*jr/max(float(poly(x)) for x in cand);mns.append(eta);maxNs.append(nr*imr/emr)
    assert min(mns)>=cert['eta_lower']-1e-12 and max(maxNs)<=cert['noise_upper']+1e-12
    # Coupling-cut necessary resource, independent of external rates.
    target=.99;Jreq=2*math.sqrt(target*im*io)/(1-target);Preq=power_per_photon*(Jreq*1e6/g0)**2;Rreq=DT4/Preq
    Qreq=math.sqrt((4*target/(1-target)**2)*(fm/(2*Qm))*(fo/2)*h*fp*(2*math.pi*fp)/(g0*g0*min(Pmax,DT4/Rth)))
    # Wall energy only for declared pump and idealized fridge incremental load.
    sig_m=h*fm*p['band_Hz'];sig_o=h*fo*p['band_Hz']*etab*p['mw_line_transmission']*p['optical_line_transmission'];source=P/p['pump_line_transmission'];laser=source/p['laser_wall_efficiency'];cryo=P*(300/T0-1)/p['cryo_fraction_Carnot'];system=sig_o/(sig_m+laser+cryo)
    # Loaded coupling targets: 50-ohm series capacitor approximation; exact circuit
    # input admittance G=R/(R^2+(1/(omega*C_c))^2).
    Ct=field['electrostatic'][-1]['C_total_F'];Gext=2*math.pi*2*em*1e6*Ct;Rline=50.;Ccouple=(1/(2*math.pi*fm*math.sqrt(Rline/Gext-Rline**2))) if Gext<1/Rline else None
    data={'name':name,'g0_Hz':g0,'Qm':Qm,'Qo':Qo,'Qp':Qp,'R4_K4_per_W':Rth,'Pcap_W':Pcap,'P_W':P,'n_p':P/power_per_photon,'J_MHz':j,'im_MHz':im,'io_MHz':io,'em_MHz':em,'eo_MHz':eo,'C_coupler_F':Ccouple,'T_K':T,'noise_input':Nadd,'eta_center':eta0,'eta_band':etab,'upper_center_cut_at_Pcap':capupper(im,io,Jcap),'robust_certificate':cert,'robust_sample_min':min(mns),'robust_sample_p05':float(np.quantile(mns,.05)),'robust_sample_median':float(np.median(mns)),'robust_sample_max_noise':max(maxNs),'scattering_unitarity_max_residual':resid,'thermal_logical_band':rail(etab,etab*Nadd),'logical_robust_bound':rail(cert['eta_lower'],cert['eta_lower']*cert['noise_upper']),'boSonic_antidegradable_band':bool(etab*(1-Nadd)<=.5),'Jreq_99_MHz':Jreq,'P_required_99_center_W':Preq,'max_R4_for_99_center_K4_W':Rreq,'equal_optical_Q_required_99_center':Qreq,'wall_incremental_W':laser+cryo,'source_pump_W':source,'system_energy_efficiency':system,'nominal_end_to_end_band_eta':etab*p['mw_line_transmission']*p['optical_line_transmission'],'numeric_search_success':bool(sol.success),'spectrum':samples}
    print(name, {key:data[key] for key in ['P_W','J_MHz','em_MHz','eo_MHz','eta_center','eta_band','upper_center_cut_at_Pcap','robust_sample_min','P_required_99_center_W','equal_optical_Q_required_99_center','system_energy_efficiency']},'robust',cert['eta_lower'],'logical',data['thermal_logical_band'],flush=True)
    return data
if __name__=='__main__':
    rows=[run(s) for s in scenarios]
    (ROOT/'data/device_results_v10.json').write_text(json.dumps({'scope':'specified reduced Markov circuit + assumed thermal/optical properties; no device validation','python':platform.python_version(),'numpy':np.__version__,'thermal_R4_slab':R4,'tolerance_box':{'external_rates_relative':.05,'internal_rates_relative':.1,'g0_relative':.1,'pump_Q_relative':.1,'power_relative':.05,'R4_relative':.1,'detuning_MHz':.5},'rows':rows},indent=2))
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
    for r in rows:
      s=np.array(r['spectrum']);axs[0].plot(s[:,0],100*s[:,1],label=r['name'].replace('_',' '))
    axs[0].set_xlabel('Detuning (MHz)');axs[0].set_ylabel('Photon conversion (%)');axs[0].set_yscale('log');axs[0].legend(fontsize=6);axs[0].grid(alpha=.2)
    x=np.arange(len(rows));axs[1].bar(x-.18,[100*r['eta_band'] for r in rows],width=.36,label='Nominal');axs[1].bar(x+.18,[100*r['robust_certificate']['eta_lower'] for r in rows],width=.36,label='Box-certified lower');axs[1].set_xticks(x,[r['name'].replace('_','\n') for r in rows],fontsize=6);axs[1].set_ylabel('Worst band conversion (%)');axs[1].legend(fontsize=8);axs[1].grid(axis='y',alpha=.2);fig.savefig(ROOT/'figures/system_performance_v10.pdf');plt.close(fig)
