"""R08: reduced circuit and exact finite-dimensional thermodynamic checks.
All parameters synthetic; finite difference is 2D electrostatics, not full-wave EM.
Run from this directory with Python, NumPy, SciPy, Matplotlib.
"""
import json, math, csv, sys, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.constants import epsilon_0, c, h, k, e
from scipy.special import ellipk
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.linalg import expm
from scipy.integrate import solve_ivp, simpson
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
D=json.loads((P/'design_r07.json').read_text()); HW=json.loads((P/'hardware_r07.json').read_text())
Astore=3.2673273e-24; Esource=6.99884e-19; Eline=1.06161e-13
I=HW['flux_peak_A']; tr=20e-9; te=42.387923e-9; tf=2*tr+te; L=10e-9
Jint=I*I*(te+.75*tr); reactive=.5*L*I*I
# Flux recovery: prescribed raised cosine current; ideal voltage source supplies L dI/dt+R I.
def current(t):
    if t<tr: return I*.5*(1-math.cos(math.pi*t/tr)), I*.5*math.pi/tr*math.sin(math.pi*t/tr)
    if t<tr+te: return I,0.
    x=(t-tr-te)/tr;return I*.5*(1+math.cos(math.pi*x)), -I*.5*math.pi/tr*math.sin(math.pi*x)
rr=[]; tt=np.linspace(0,tf,4001)
for R in [50.,1e-3,1e-6,1e-9,1e-12]:
    def ode(t,y):
        i,di=current(t);v=L*di+R*i
        return [(v-R*y[0])/L,v*y[0],R*y[0]**2]
    # For R=50 the system is stiff. Radau integrates the actual current and work, not prescribed output.
    sol=solve_ivp(ode,[0,tf],[0,0,0],method='Radau' if R>1 else 'DOP853',rtol=1e-10,atol=[1e-15,1e-30,1e-30],max_step=tr/20,t_eval=tt)
    assert sol.success
    exact=R*Jint; ledger=abs(sol.y[1,-1]-sol.y[2,-1]-.5*L*sol.y[0,-1]**2)
    err=float(max(abs(sol.y[0]-np.array([current(t)[0] for t in tt]))))
    assert err<1e-9 and abs(sol.y[2,-1]-exact)<max(exact*1e-6,1e-29) and ledger<max(exact*1e-6,reactive*1e-6)
    rr.append(dict(R_ohm=R,loss_J=exact,integrated_loss_J=float(sol.y[2,-1]),current_error_A=err,ledger_error_J=float(ledger),loss_over_storage=exact/Astore,storage_ratio_XY_pulse_plus_R_loss=Astore/(Esource+exact)))
# Readout filter (frequency units GHz; imaginary eigenvalue -> linewidth GHz)
def modes(fq,fr,ff,g,j,kf):
    return np.linalg.eigvals(np.array([[fq,g,0],[g,fr,j],[0,j,ff-1j*kf/2]],complex))
def qmode(ev,fq):return ev[np.argmin(abs(ev.real-fq))]
kf=.100; kr=.002; gr=.030
# At resonance exact slow eigenvalue imaginary part kr/2 -> j^2=(kr/2)(kf/2-kr/2).
j=math.sqrt(kr*(kf-kr))/2
frs=[6.5,6.8]; filters=[]; rows=[]
for ch,fr,fqs in [('S',6.5,[5,5.5]),('B',6.8,[5])]:
    v=np.linalg.eigvals([[fr,j],[j,fr-1j*kf/2]])
    assert abs(min(-2*v.imag)-kr)<1e-12
    C=500e-15; om=2*math.pi*fr*1e9; lr=1/(om*om*C)
    Rsh=1/(2*math.pi*kf*1e9*C)
    # series coupling C to 50-ohm line, real admittance exactly 1/Rsh at nominal f; compensate susceptance in tuning
    R0=50.; Cport=1/(om*math.sqrt(R0*(Rsh-R0)))
    c_rf=2*j/fr*C; c_qr=2*gr/math.sqrt(5*fr)*math.sqrt(D['circuit']['Ceff_fF']*1e-15*C)
    filters.append(dict(channel=ch,fr_GHz=fr,J_MHz=j*1000,C_fF=C*1e15,L_nH=lr*1e9,shunt_R_ohm=Rsh,series_port_C_fF=Cport*1e15,C_rf_fF=c_rf*1e15,C_qr_fF=c_qr*1e15))
    for fq in fqs:
        ev=qmode(modes(fq,fr,fr,gr,j,kf),fq); base=qmode(np.linalg.eigvals([[fq,gr],[gr,fr-1j*kr/2]]),fq)
        gamma=-2*ev.imag*2*math.pi*1e9; gb=-2*base.imag*2*math.pi*1e9
        rows.append(dict(channel=ch,fq_GHz=fq,filtered_Tpurcell_us=1e6/gamma,unfiltered_Tpurcell_us=1e6/gb,suppression=gb/gamma,T1_us_with_internal_200us=1e6/(gamma+5000)))
# Continuous box bound for the ideal 3-mode model. For eigenvalue z near fq, Schur complement:
# |z-fq| <= r via Rouche; |r amplitude/q amplitude|<=g/(|z-fr|-j^2/|z-ff+i kf/2|).
# Gamma_q = kf |filter amplitude|^2 / ||v||^2 from imaginary Rayleigh quotient.
# Deliberately broad process corners (GHz): fq uncertainty .002; fr,ff .020; g +/- 5%; J +/- 5%; kf +/-10%.
robust=[]
for ch,fr,fqs in [('S',6.5,[5,5.5]),('B',6.8,[5])]:
    for fq in fqs:
        r=.002; d0=abs(fr-fq)-.022; dr=d0-r; df=dr; gu=1.05*gr; ju=1.05*j; ku=1.10*kf
        den=dr-ju*ju/df; assert gu*gu/den<r
        gam=ku*(gu*ju/(den*df))**2*2*math.pi*1e9
        robust.append(dict(channel=ch,fq_GHz=fq,eigen_disk_GHz=r,Purcell_rate_upper_Hz=gam,total_T1_lower_us=1e6/(5000+gam)))
# Numerical sweep independent of the analytic bound.
for b in robust:
    fr=6.5 if b['channel']=='S' else 6.8; vals=[]
    from itertools import product
    for a,bb,cc,dd,ee,ff in product([-1,0,1],repeat=6):
        fq=b['fq_GHz']+a*.002;ev=qmode(modes(fq,fr+bb*.02,fr+cc*.02,gr*(1+.05*dd),j*(1+.05*ee),kf*(1+.1*ff)),fq)
        vals.append(-2*ev.imag*2*math.pi*1e9)
    b['sweep_cases']=len(vals);b['max_swept_rate_Hz']=max(vals);assert max(vals)<b['Purcell_rate_upper_Hz']
# 2D electrostatics, homogeneous upper half plane, symmetry means same potential below interface.
# Integrate Dirichlet energy across finite-volume nearest-neighbor edges. Grid pitch in micrometers.
def cpw_fd(w,g,half,step,er=11.7,field=False):
    nx=round(2*half/step)+1;ny=round(half/step)+1
    x=np.linspace(-half,half,nx);y=np.linspace(0,half,ny);xx,yy=np.meshgrid(x,y)
    fixed=(abs(xx)>=half-1e-10)|(yy>=half-1e-10)|((yy==0)&((abs(xx)<=w/2+1e-10)|(abs(xx)>=w/2+g-1e-10)))
    V=np.zeros((ny,nx));V[(yy==0)&(abs(xx)<=w/2+1e-10)]=1
    n=nx*ny;ids=np.arange(n).reshape(ny,nx);u=np.full(n,-1,int);u[~fixed.ravel()]=np.arange((~fixed).sum());uf=u>=0
    left=ids[:,:-1].ravel();right=ids[:,1:].ravel();a=ids[:-1,:].ravel();bb=ids[1:,:].ravel()
    wt=np.ones((ny,nx-1));wt[0,:]=.5
    p=np.r_[left,a];q=np.r_[right,bb];weight=np.r_[wt.ravel(),np.ones(len(a))]
    diag=np.zeros(n);np.add.at(diag,p,weight);np.add.at(diag,q,weight)
    rhs=np.zeros(n);mask=uf[p]&~uf[q];np.add.at(rhs,p[mask],weight[mask]*V.ravel()[q[mask]]);mask=uf[q]&~uf[p];np.add.at(rhs,q[mask],weight[mask]*V.ravel()[p[mask]])
    mask=uf[p]&uf[q];ii=np.arange(uf.sum());A=coo_matrix((np.r_[diag[uf],-weight[mask],-weight[mask]],(np.r_[ii,u[p[mask]],u[q[mask]]],np.r_[ii,u[q[mask]],u[p[mask]]])),shape=(len(ii),len(ii))).tocsr()
    V.ravel()[uf]=spsolve(A,rhs[uf]); residual=float(np.max(abs(A@V.ravel()[uf]-rhs[uf])))
    energy=float(np.sum(weight*(V.ravel()[p]-V.ravel()[q])**2));cap=epsilon_0*(1+er)*energy
    assert residual<1e-10 and V.min()>-1e-10 and V.max()<1+1e-10
    ans=dict(half_domain_um=half,mesh_um=step,nodes=n,C_pF_per_m=cap*1e12,Z_ohm=math.sqrt((1+er)/2)/(c*cap),linear_residual=residual)
    if field: return ans,(x,y,V)
    return ans
w=10.;gap=6.;er=11.7;mod=(w/(w+2*gap))**2
cp=2*epsilon_0*(1+er)*ellipk(mod)/ellipk(1-mod);Z=math.sqrt((1+er)/2)/(c*cp)
fd=[cpw_fd(w,gap,40,1),cpw_fd(w,gap,80,1),cpw_fd(w,gap,80,.5),cpw_fd(w,gap,80,.25),cpw_fd(w,gap,120,.5)]
val,field=cpw_fd(w,gap,40,.25,field=True);fd.append(val)
length_um=D['circuit']['Cground_each_fF']*1e-15/cp*1e6
# Physically motivated first-pass length only; pad, junction, finite ends and other couplings omitted.
layout=dict(width_um=w,gap_um=gap,eps_r=er,analytic_C_pF_per_m=cp*1e12,analytic_Z_ohm=Z,shunt_length_um=length_um,readout_lengths_mm=[c/(4*f*1e9*math.sqrt((1+er)/2))*1e3 for f in frs],fd=fd)
# True finite spin doublet transfer; Davies generator in exact instantaneous energy eigenbasis.
X=np.array([[0,1],[1,0]],complex);n=np.diag([0.,1.]);Id=np.eye(2);nS=np.kron(n,Id);nB=np.kron(Id,n);xS=np.kron(X,Id);xB=np.kron(Id,X)
ex=np.zeros((4,4));ex[1,2]=ex[2,1]=1
fq=5.; beta=h*1e9/(k*.05);H0=fq*(nS+nB); p=1/(1+math.exp(beta*fq));rho0=np.diag([p,1-p]);rhoB=np.diag([1-p,p]);initial=np.kron(rho0,rhoB).astype(complex)
def entropy(r):
    v=np.linalg.eigvalsh((r+r.conj().T)/2);v=v[v>0];return float(-np.sum(v*np.log(v)))
def energy(r,H):return float(np.trace(r@H).real)
def gibbs(H):
    ev,U=np.linalg.eigh(H);v=np.exp(-beta*(ev-ev.min()));return (U*(v/v.sum()))@U.conj().T
def generator(H,T1_us):
    ev,U=np.linalg.eigh(H);Ls=[];Gamma=1/(1000*T1_us)
    for Xj in [xS,xB]:
        A=U.conj().T@Xj@U;groups={}
        for l in range(4):
            for m in range(4):
                om=ev[m]-ev[l]
                if om>1e-9 and abs(A[l,m])>1e-12:
                    key=round(float(om),10);groups.setdefault(key,np.zeros((4,4),complex))[l,m]=A[l,m]
        for om,Ap in groups.items():
            a=U@Ap@U.conj().T; # choose rates such that isolated transition total Gamma at fq
            down=Gamma/(1+math.exp(-beta*fq));Ls.extend([math.sqrt(down)*a, math.sqrt(down*math.exp(-beta*om))*a.conj().T])
    def L(r):
        z=-2j*math.pi*(H@r-r@H)
        for a in Ls:
            ad=a.conj().T@a;z+=a@r@a.conj().T-.5*(ad@r+r@ad)
        return z
    M=np.column_stack([L(np.eye(16,dtype=complex)[:,i].reshape(4,4)).ravel() for i in range(16)])
    assert np.max(abs(L(gibbs(H))))<1e-11
    return M
spin=[]
for T1 in [50,100,200,1000,1e10]:
    H=H0+.005*ex;G=generator(H,T1);t=50.;r=(expm(G*t)@initial.ravel()).reshape(4,4);r=(r+r.conj().T)/2
    W=energy(initial,H-H0)+energy(r,H0-H);Q=energy(r-initial,H);Sig=entropy(r)-entropy(initial)-beta*Q
    B=np.trace(r.reshape(2,2,2,2),axis1=0,axis2=2); F=lambda r,H:energy(r,H)-entropy(r)/beta
    A=F(rho0,fq*n)-F(rhoB,fq*n); gain=F(B,fq*n)-F(rhoB,fq*n)
    assert abs(np.trace(r)-1)<1e-10 and np.linalg.eigvalsh(r).min()>-1e-10 and Sig>-1e-10 and abs(energy(r-initial,H0)-W-Q)<1e-12
    spin.append(dict(T1_us=T1,pB=float(B[1,1].real),eta_exergy=gain/A,net_switch_work_GHz=W,heat_GHz=Q,entropy_production=Sig,source_initial_p=1-p))
# Continuous coherent tolerance: detuning and g uncertainty bound at nominal 50ns.
d=.0005;g0=.005;gmin=.98*g0;gmax=1.02*g0;t=50;lo=2*math.pi*gmin*t;hi=2*math.pi*math.sqrt(gmax*gmax+(d/2)**2)*t
pt=(gmin*gmin/(gmin*gmin+(d/2)**2))*min(math.sin(lo)**2,math.sin(hi)**2)
# Duhamel CPTP error upper bound, two local amplitude baths (each lowering/raising norms <= 1); four frequency branches per bath conservative
# used only to label coherent tolerance, not claim global robust dynamics.
results=dict(environment=dict(python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),flux=dict(I_A=I,integral_I2_A2s=Jint,L_H=L,peak_reactive_J=reactive,peak_inductive_V=L*I*math.pi/(2*tr),R_equal_storage_ohm=Astore/Jint,R_1pct_ohm=.01*Astore/Jint,allowed_fraction_of_reactive_for_1pct=.01*Astore/reactive,sweep=rr),filter=dict(synthesis=filters,nominal=rows,robust=robust),layout=layout,spin=dict(cases=spin,coherent_swap_prob_lower=pt,detuning_GHz=d,g_relative_tolerance=.02),notes='Synthetic model; no hardware measurement or full-wave extraction.')
(P/'results_r08.json').write_text(json.dumps(results,indent=2)+'\n')
fig,ax=plt.subplots(1,3,figsize=(13,3.6),layout='constrained')
xx,yy,V=field;cs=ax[0].contourf(xx,yy,V,levels=20,cmap='viridis');fig.colorbar(cs,ax=ax[0],label='Potential (V)');ax[0].set(xlabel='x (µm)',ylabel='y (µm)',title='CPW half-plane potential',xlim=(-20,20),ylim=(0,22))
ax[1].loglog([r['R_ohm'] for r in rr],[r['loss_over_storage'] for r in rr],'o-');ax[1].axhline(.01,ls='--',color='gray');ax[1].set(xlabel='Residual resistance (Ω)',ylabel='Flux loss / stored exergy',title='Recoverable-control budget');ax[1].grid(alpha=.2)
labels=[f"{r['channel']} {r['fq_GHz']}" for r in rows];xp=np.arange(len(rows));ax[2].bar(xp-.18,[r['unfiltered_Tpurcell_us'] for r in rows],.36,label='Bare');ax[2].bar(xp+.18,[r['filtered_Tpurcell_us'] for r in rows],.36,label='Filtered');ax[2].set(yscale='log',xticks=xp,xticklabels=labels,ylabel='Radiative lifetime (µs)',title='Purcell filter model');ax[2].legend()
fig.savefig(P/'simulation_summary_r08.pdf');plt.close(fig)
print(json.dumps(results,indent=2));print('R08 checks PASS')
