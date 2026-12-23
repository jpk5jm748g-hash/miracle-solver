"""R48: 3-D annular weighting-mode sensor, all-64 syndrome algebra and passive noise bounds.
No instrument hardware fidelity is inferred from weighting-mode contrast alone.
"""
import json
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.interpolate import RectBivariateSpline
from scipy.special import ndtri
from scipy.constants import h, k, e, epsilon_0,mu_0,pi
from scipy.optimize import brentq
from compute_R48_finite_electrodes import matrices
P=Path(__file__).resolve().parent

def sensor(nr,nt,nz):
 rr,tt,zz,ap,am,az,B,ir2=matrices(nr,nt,nz)
 w=np.zeros((nr,nt,nz))
 # one finite physically localized pickup electrode patch on the inner cylindrical surface:
 # 2 azimuthal patches spanning -pi/6...pi/6, and two vertical bands covering |z| < 0.5 a.
 for kk,z in enumerate(zz):
   if abs(z)<.5:
     w[0,:,kk]=(abs((tt+np.pi)%(2*np.pi)-np.pi)<np.pi/6).astype(float)
 wh=np.fft.fft(w,axis=1)
 for m in range(nt):
  lam=(2*np.sin(np.pi*m/nt)/(2*np.pi/nt))**2
  A=B+diags(lam*ir2)
  rhs=np.zeros((nr-2,nz-2),complex)
  rhs[0,:]+=am[0]*wh[0,m,1:-1]
  rhs[-1,:]+=ap[-1]*wh[-1,m,1:-1]
  rhs[:,0]+=az*wh[1:-1,m,0]
  rhs[:,-1]+=az*wh[1:-1,m,-1]
  lu=splu(A)
  rhs=rhs.reshape(-1)
  wh[1:-1,m,1:-1]=(lu.solve(rhs.real)+1j*lu.solve(rhs.imag)).reshape((nr-2,nz-2))
 # Evaluate Fourier interpolation of smooth interior mode via cubic r,z splines.
 def weighted(r,theta,z):
  v=0j
  for m in range(nt):
    signed=m if m<=nt//2 else m-nt
    splR=RectBivariateSpline(rr,zz,wh[:,m,:].real,kx=3,ky=3)
    splI=RectBivariateSpline(rr,zz,wh[:,m,:].imag,kx=3,ky=3)
    v+=(splR(r,z)[0,0]+1j*splI(r,z)[0,0])*np.exp(1j*signed*(theta-np.pi/nt))
  return float(v.real/nt)
 qp=weighted(1.,0.,0.)
 qm=weighted(1.,np.pi,0.)
 return {'grid':[nr,nt,nz],'sensor_weight_plus':qp,'sensor_weight_minus':qm,'charge_contrast_e':abs(qp-qm),
   'readout_patch':'inner cylinder b=.5a, abs(theta)<pi/6, abs(z)<.5a; all remaining boundary grounded',
   'physical_material_transfer_function':False}

r=[]
for shape in [(42,36,19),(60,48,25),(84,72,33),(120,96,49)]:
 q=sensor(*shape);r.append(q);print('READOUT',q['grid'],q['charge_contrast_e'],flush=True)

rf=json.load(open(P/'electrode_fd.json'))
secular=np.array(rf['grid_results'][-1]['calibration']['Floquet_secular_fraction'])*1e9
orig=np.array([84.531e6,89.737e6,127.191e6])
Tlist=[300.,4.,.01,.001,.0005,.0002]

def p_ground(f,T):
 if T<=0:return 1.
 return float(np.prod(-np.expm1(-h*f/(k*T))))
thermal={str(T):{'calibrated_single_proton_3d_ground_prob':p_ground(secular,T),
      'original_R42_single_proton_3d_ground_prob':p_ground(orig,T),
      'calibrated_six_independent_preparations_all_ground':p_ground(secular,T)**6} for T in Tlist}
R45budget=0.01-0.0081891093626
Tmax=brentq(lambda T:2*(1-p_ground(secular,T)**6)-R45budget,1e-8,.1)
TmaxOrig=brentq(lambda T:2*(1-p_ground(orig,T)**6)-R45budget,1e-8,.1)
# Six independent symmetric binary readout flips: classical-output trace/dia norm
# is exactly 2[1-(1-p)^6]. This is stronger than a six-measurement
# p<.001 benchmark since R45 residual is ~0.001811.
preq=1-(1-R45budget/2)**(1/6)
qcontrast=r[-1]['charge_contrast_e']
sigreq=qcontrast/(2*ndtri(1-preq))
# 64 syndrome ideal Bell pairs: XX and ZZ on pairs 01 23 45.
I=np.eye(2);X=np.array([[0,1],[1,0]],complex);Zp=np.diag([1,-1])
kr=lambda matrices:__import__('functools').reduce(np.kron,matrices)
stabs=[]
for j in range(3):
 for A in (Zp,X):
  ops=[I]*6
  ops[2*j]=A;ops[2*j+1]=A
  stabs.append(kr(ops))
# align syndrome order first all ZZ then all XX as R42 prior
stabs=[stabs[i] for i in (0,2,4,1,3,5)]
projs=[]
for bits in range(64):
 Pi=np.eye(64,dtype=complex)
 for j,S in enumerate(stabs): Pi=Pi@(.5*(np.eye(64)+((-1)**((bits>>j)&1))*S))
 projs.append(Pi)
assert np.max(abs(sum(projs)-np.eye(64)))<1e-14
assert max(abs(np.trace(Q).real-1) for Q in projs)<1e-14
assert max(np.linalg.norm(projs[i]@projs[j]) for i in range(64) for j in range(i))<1e-12
# Classical readout channel on the exactly 64 labels.
Rmat=np.zeros((64,64))
for truth in range(64):
 for measured in range(64):
  d=(truth^measured).bit_count()
  Rmat[measured,truth]=preq**d*(1-preq)**(6-d)
assert abs(np.linalg.norm(Rmat[:,0]-np.eye(64)[:,0],ord=1)-R45budget)<1e-12
# Reference copper material separate from fabricated copper: use nominal sigma.
sigma_ref=5.8e7;fRF=1e9;omega=2*pi*fRF;film=100e-9
skin=np.sqrt(2/(mu_0*sigma_ref*omega))
Rsq=1/(sigma_ref*film)
# Ground state occupancy and charge-noise model are different physical assumptions.
out={'finite_annulus_weighting_mode':r,
      'R45_residual_trace_norm_budget':R45budget,
      'ideal_six_stabilizer_syndrome_projectors_rank':1,
      'number_of_orthogonal_syndrome_outcomes':len(projs),
      'ideal_instrument_all_64_outcomes_exact_finite_matrix_check':True,
      'readout_only_independent_flip_error_per_stabilizer_max':float(preq),
      'readout_only_64label_diamond_distance':float(2*(1-(1-preq)**6)),
      'required_sensor_sigmaQ_e_at_finest_calculated_weighting_mode':float(sigreq),
      'readout_requires_Gaussian_noise_independent_at_each_step':True,
      'readout_hardware_certified':False,
      'passive_thermal_RF_proton_secular_Hz':secular.tolist(),
      'original_R42_secular_Hz':orig.tolist(),
      'thermal_Gibbs_ground_populations':thermal,
      'max_passive_Gibbs_temperature_K_for_6x_pure_3D_ground_prep_at_entire_R45_residual':float(Tmax),
      'max_original_R42_passive_Gibbs_temperature_K':float(TmaxOrig),
      'six_prep_trace_norm_condition':'2*(1-prod_j(1-exp(-h*f_j/(kBT)))**6) <= 0.0018108906374',
      'thermal_condition_is_not_a_no_go_for_active_cooling_or_other_codes':True,
      'nominal_copper_sigma_S_per_m':sigma_ref,
      'nominal_copper_RF_skin_depth_m':float(skin),
      'illustrative_100nm_film_sheet_resistance_ohm_per_square':float(Rsq),
      'copper_dielectric_phonon_actual_loss_measured':False,
      'material_noise_actual_sensor_preparation_qualified':False,
      'references':['NIST CODATA 2022 constants','R42 readout weighting analysis','R45 instrument norm theorem']}
(P/'sensor_thermal.json').write_text(json.dumps(out,indent=2))
print('THERMAL',secular,'Tmax one risk',Tmax,'300K',thermal[str(300.)], 'reqerr',preq,'charge sigma',sigreq,'copper δ',skin)
