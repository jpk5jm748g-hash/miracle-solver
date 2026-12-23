"""Evaluate closed-form scattering and Fourier-mode thermoelastic solutions.
No mesh FEM or material fitting. Reproduce from package root: python code/reproduce.py
"""
import numpy as np, math, json, csv
from pathlib import Path
from math import pi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; (ROOT/'data').mkdir(exist_ok=True); (ROOT/'figures').mkdir(exist_ok=True)
h=6.62607015e-34; kb=1.380649e-23; c=299792458.
# Cyclic rate units MHz: literature amplitude rates 3,21; use doubled values as ASSUMED intrinsic rates.
ki,gi,G=6.,42.,39.
C0=4*G*G/(ki*gi); s=math.sqrt(1+C0)
ke,ge=ki*s,gi*s
k,g=ki+ke,gi+ge
a,b=k/2,g/2; D=a*b+G*G; B=a*a+b*b-2*G*G
eta=ke*ge*G*G/D**2
bw=2*math.sqrt(2*D*D/(B+math.sqrt(B*B+4*D*D)))
f=np.linspace(-500,500,2001)
S=np.empty((len(f),4,4),complex)
W=np.array([[math.sqrt(ke),0,math.sqrt(ki),0],[0,math.sqrt(ge),0,math.sqrt(gi)]])
for j,d in enumerate(f):
    S[j]=np.eye(4)-W.T@np.linalg.solve(np.array([[a-1j*d,1j*G],[1j*G,b-1j*d]]),W)
un=np.max(abs(S.conj().transpose(0,2,1)@S-np.eye(4)))
trans=abs(S[:,1,0])**2; refl=abs(S[:,0,0])**2
formula=ke*ge*G*G/((D-f*f)**2+(a+b)**2*f*f)
np.savetxt(ROOT/'data'/'scattering.csv',np.column_stack((f,trans,refl,abs(S[:,2,0])**2,abs(S[:,3,0])**2)),delimiter=',',header='detuning_MHz,conversion,reflection,optical_internal,mechanical_internal',comments='')
# Scalar periodic thermoelastic reduction: effective 1D, constrained longitudinal strain.
R=5e-4; r=2e-5; L=2*pi*R; V=L*pi*r*r; sig=5e-6; E=1e-8
rho=2201.; n=1.44444; vs=5945.6; M=rho*vs**2
K=35.4e9; alpha=0.52e-6; beta=3*K*alpha
kt=1.3; T=298.15; Cp=kt/7.5e-7; Cv=Cp-T*beta**2/K
di=2*pi*0.1e6; de=2*pi*0.1e6
ts=np.linspace(0,5e-7,401)
def modal(N, times=ts, save=False):
    m=np.arange(1,N+1); q=m/R
    A=np.zeros((N,3,3),complex)
    A[:,0,1]=A[:,1,0]=1j*q*vs
    A[:,1,2]=A[:,2,1]=-1j*q*beta*math.sqrt(T/(rho*Cv))
    A[:,1,1]=-di-de; A[:,2,2]=-kt/Cv*q*q
    l,U=np.linalg.eig(A); Uinv=np.linalg.inv(U)
    z0=E/(V*math.sqrt(Cv*T))*np.exp(-.5*(sig*q)**2)
    init=np.zeros((N,3),complex); init[:,2]=z0
    coef=np.einsum('nij,nj->ni',Uinv,init)
    coeff=U*coef[:,None,:]
    y=np.einsum('nki,nti->ntk',coeff,np.exp(l[:,None,:]*times[None,:,None]))
    zero=.5*V*(E/(V*math.sqrt(Cv*T)))**2
    initial=V*np.sum(z0*z0)+zero
    stored=V*np.sum(abs(y)**2,axis=(0,2))+zero
    mech=V*np.sum(abs(y[:,:,:2])**2,axis=(0,2))
    z=l[:,:,None]+l[:,None,:].conj()
    def integrate(t):
        kernel=np.full_like(z,t); mask=abs(z)>1e-20
        kernel[mask]=np.expm1(z[mask]*t)/z[mask]
        return np.real(np.einsum('nki,nkj,nij->nk',coeff,coeff.conj(),kernel))
    I=integrate(times[-1]); out=2*V*de*I[:,1].sum()
    heat=2*V*np.sum(kt/Cv*q*q*I[:,2]); loss=out*di/de
    # Energy-norm contractivity yields absolute omitted-mode energy upper bound, all times.
    aa=sig/R; tail=2*zero*math.sqrt(pi)/(2*aa)*math.erfc(aa*N)
    if save:
        np.savetxt(ROOT/'data'/'thermal_time.csv',np.column_stack((times,stored,mech)),delimiter=',',header='time_s,quadratic_available_energy_J,elastic_kinetic_J',comments='')
        plt.figure(figsize=(6.2,3.5)); plt.plot(times*1e9,mech*1e15); plt.xlabel('Time (ns)'); plt.ylabel('Elastic + kinetic energy (fJ)'); plt.grid(alpha=.3); plt.tight_layout(); plt.savefig(ROOT/'figures'/'thermal.pdf'); plt.close()
    return dict(N=N,initial_free_J=float(initial),peak_mech_J=float(mech.max()),out_J=float(out),heat_J=float(heat),internal_mech_J=float(loss),final_free_J=float(stored[-1]),ledger_relative=float(abs(initial-stored[-1]-out-heat-loss)/initial),eig_relative=float(np.max(np.linalg.norm(A@U-U*l[:,None,:],axis=(1,2))/np.linalg.norm(A,axis=(1,2)))),max_real_eig=float(l.real.max()),peak_mech_time_ns=float(times[mech.argmax()]*1e9),tail_bound_J=tail,max_eigenbasis_condition=float(np.max(np.linalg.cond(U))))
thermal=[modal(i,save=i==1024) for i in (128,256,512,1024)]
fine=modal(512,np.linspace(0,5e-7,3201))
ratio=11e9/(c/1550e-9); fB=2*n*vs/1550e-9
mopt=round(2*pi*R*n/1550e-9)
res=dict(C0=C0,eta=eta,k_external_MHz=ke,gamma_external_MHz=ge,k_total_MHz=k,gamma_total_MHz=g,central_FWHM_MHz=bw,max_unitarity_error=float(un),max_formula_error=float(np.max(abs(trans-formula))),optical_to_acoustic_energy_ratio=ratio,one_step_energy_efficiency=eta*ratio,n_th_300K=1/math.expm1(h*11e9/(kb*300)),n_th_100mK=1/math.expm1(h*11e9/(kb*.1)),bulk_Brillouin_GHz=fB/1e9,ring_optical_m=mopt,ring_acoustic_m=2*mopt,ring_optical_FSR_GHz=c/(2*pi*n*R)/1e9,volume_m3=V,Cv_J_m3K=Cv,beta_Pa_K=beta,M_Pa=M,initial_peak_temperature_K=E/(pi*r*r*math.sqrt(2*pi)*sig*Cv),thermal=thermal,thermal_time_refinement=fine,thermal_out_over_absorbed=thermal[-1]['out_J']/E,thermal_available_over_absorbed=thermal[-1]['initial_free_J']/E)
assert un<1e-12 and res['max_formula_error']<1e-12
assert max(t['ledger_relative'] for t in thermal)<1e-9
assert max(t['eig_relative'] for t in thermal)<1e-12
assert abs(thermal[-1]['out_J']-thermal[-2]['out_J'])<1e-18
with open(ROOT/'data'/'results.json','w') as file: json.dump(res,file,indent=2)
plt.figure(figsize=(6.2,3.5)); plt.plot(f,trans,label='Acoustic output'); plt.plot(f,refl,label='Optical reflection'); plt.plot(f,abs(S[:,2,0])**2+abs(S[:,3,0])**2,label='Internal loss'); plt.xlim(-180,180); plt.ylim(0,1.04); plt.xlabel('Signal detuning (MHz)'); plt.ylabel('Excitation-flux fraction'); plt.legend(); plt.grid(alpha=.3); plt.tight_layout(); plt.savefig(ROOT/'figures'/'scattering.pdf'); plt.close()
plt.figure(figsize=(6.2,3.5)); cc=np.logspace(-2,6,600); opt=(np.sqrt(1+cc)-1)/(np.sqrt(1+cc)+1); plt.semilogx(cc,opt); plt.scatter([C0],[eta],label='Literature-rate scenario'); plt.axhline(.99,linestyle='--',label='99% target'); plt.xlabel('Intrinsic cooperativity'); plt.ylabel('Optimal excitation conversion'); plt.ylim(0,1.02); plt.legend(); plt.grid(alpha=.3); plt.tight_layout(); plt.savefig(ROOT/'figures'/'optimum.pdf'); plt.close()
print(json.dumps(res,indent=2))
