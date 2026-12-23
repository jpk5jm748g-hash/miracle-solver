"""Independent floating-point checks; collocation spectra are diagnostics only."""
import json, platform, numpy as np, scipy
from scipy.linalg import expm
from scipy.integrate import quad
from pathlib import Path
from r06_wave import run
D=Path(__file__).resolve().parent
C=json.loads((D/'r08_certificate.json').read_text()); A=json.loads((D/'r07_certificate.json').read_text())
rows=[]
# Avoid numerical claims of convergence beyond sampled frequencies; n=4,6 are coarse.
for n in [4,6]:
    for q in [.1,.5,.95,.999,1.,1.001,1.05,2.,4.,8.,12.,20.]:
        for m in [0,16]:
            r=run(n,q,m,na=36,nphi=128); rows.append(r); print(json.dumps(r),flush=True)
        (D/'r08_spectrum.json').write_text(json.dumps(dict(note='Discretized point/volume collocation diagnostics, not rigorous continuum bounds. Sampling only.',rows=rows),indent=2))
# Check algebraic scalar feedback and finite-pulse lower bound at parameter corners.
s=C['selected']; Rlo,Rhi,Dlo,Dhi=A['R_lower'],A['R_upper'],A['D_lower'],A['D_upper']; miss=.00511626375
vals=[]; g=1e4; tp=np.pi/(2*g); T=1000.; nr=s['nr']+s['dephasing']; tpow=s['transmission_power']; eps=s['detuning_norm']
for rad in [0,s['reflection_amplitude']]:
  for phase in np.linspace(0,2*np.pi,33):
    r=rad*np.exp(1j*phase); v=(1-abs(r)**2)/abs(1-r)**2
    assert abs(v-(1+2*(r/(1-r)).real))<1e-13
    for R in (Rlo,Rhi):
      for loss in (Dlo,Dhi):
        for dark in (0,A['dark_total_upper']):
          for de in (-213,213):
            k=R-miss; rate=k*v+miss+loss+nr; delta=de+k*(r/(1-r)).imag
            B=-np.diag([rate,dark+nr])/2-1j*np.diag([delta/2,-delta/2]); U=expm((B-1j*g*np.array([[0,1],[1,0]]))*tp)
            amp=(U@np.diag(np.exp(np.diag(B)*T))@U)[0,0]
            w=k*v/rate*(-np.expm1(-rate)); z=max(0,abs(amp)*w*tpow-eps*(T+2+2*tp))**2
            vals.append(float(z))
assert min(vals)>=s['cycle_lower']-1e-12
# independent quadrature of dimensionless profile and derivative norm
w=lambda u:np.exp(-4.5*u*u-1/(1-u*u)) if u<1 else 0.
I=quad(lambda u:u*u*w(u),0,1,epsabs=1e-13)[0]
J0=quad(lambda u:u*u*w(u)**2,0,1,epsabs=1e-13)[0]
J1=quad(lambda u:u*u*(9*u+2*u/(1-u*u)**2)**2*w(u)**2,0,1,epsabs=1e-13)[0]
assert I>C['high_q']['profile_I_lower'] and J0<C['high_q']['profile_J0_upper'] and J1<C['high_q']['profile_J1_upper']
res=dict(note=__doc__,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,spectral_runs=len(rows),feedback_corner_checks=len(vals),feedback_min_diagnostic=min(vals),profile_quadrature=[I,J0,J1],max_linear_residual=max(r['linear_rel_res'] for r in rows),max_energy_residual=max(r['energy_residual'] for r in rows),assertions='PASS')
(D/'r08_verification.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
