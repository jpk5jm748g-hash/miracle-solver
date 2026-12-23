"""R07: analytic finite-band cascade, heat-support and Kerr checks, exact torsional sector.
All physical values are inherited model inputs or explicit sensitivity assumptions.
No fabricated data, ab-initio computation or full open ring simulation.
"""
import json, math, pathlib, platform, sys, heapq
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigvalsh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
P=pathlib.Path(__file__).resolve().parents[1]
prev=json.loads((P/'data/r06_results.json').read_text()); inp=prev['inputs']; op=prev['rows'][0]
geo=json.loads((P/'data/r03_results.json').read_text())['geometry']
mat=json.loads((P/'data/r03_results.json').read_text())['material']
h=6.62607015e-34;c=299792458.; f=inp['f_Hz'];fs=inp['fs_Hz'];fp=fs-f; g0=inp['g0_Hz'];gi=inp['gamma_i_Hz'];d=inp['delta_Hz'];ks=inp['ks_Hz'];kp=inp['kp_Hz'];eps=inp['occupation_ratio_cap'];Q=inp['heat_W']
R=geo['R_um']*1e-6; w=geo['width_um']*1e-6; t=geo['height_um']*1e-6; L=2*math.pi*R; A=w*t; V=L*A
n=mat['n']; kT=1.3; n2=2.79e-20; vg=c/n; Np=op['Np']; U=h*fp*Np; I=vg*U/V; kn=n2*I/n*fp/Np # uniform nondispersive ring model
# Kerr scalar equation: if shift is compensated to exact resonance the small-signal
# determinant is (kappa/2)^2, but other equilibria can occur for shift >= kappa.
# In cyclic-frequency units choose total pump linewidth as sensitivity, NOT measured.
kerr=dict(volume_m3=V,circumference_m=L,pump_energy_J=U,uniform_intensity_W_m2=I,n2_m2_W=n2,index_change=n2*I,shift_Hz=kn*Np,Hz_per_photon=kn,shift_vs_1MHz=kn*Np/1e6)
# Re-optimize R06 heat-relaxed perfect recovery upper bound for each uncompensated
# Kerr-shift design budget. Heat feasibility must be checked independently.
rows=[]
for lim in (1e6,1e7,1e8,1e9,math.inf):
    N=min(inp['Np_cap'],lim/kn); aa=fs/f*ks/(4*g0*g0*N); bb=2*aa*gi+1; cc=aa*(gi*gi+4*d*d)+gi+(fp/f)*kp/eps
    x=min(inp['loaded_cap_Hz']-gi,math.sqrt(cc/aa)); gam=gi+x; z=(gam*gam/4+d*d)/g0**2
    eta=x/(aa*x*x+bb*x+cc); heat=2*math.pi*h*(fs*ks*eps*z+fp*kp*N+f*gi*eps*N)
    out=2*math.pi*h*f*x*eps*N
    rows.append(dict(shift_budget_Hz=None if math.isinf(lim) else lim,Np=N,G_Hz=g0*math.sqrt(N),load_Hz=x,efficiency=eta,heat_W=heat,output_W=out,heat_feasible=heat<=Q))
# Exact 1D ring heat-support model. N identical, ideal isothermal anchors;
# uniform Q or all Q at the midpoint of a single span. Finite anchor H is separate.
Q0=op['heat_W']; heatrows=[]
for q in (Q0,Q):
    for DT in (1.,10.,100.):
        nu=math.ceil(math.sqrt(q*L/(8*kT*A*DT))); nh=math.ceil(q*L/(4*kT*A*DT))
        heatrows.append(dict(heat_W=q,allowed_K=DT,uniform_anchor_count=nu,localized_worst_anchor_count=nh,uniform_spacing_um=L/nu*1e6,localized_spacing_um=L/nh*1e6))
# Independent exact nodal Green function for finite contact conductance H,
# periodic equal spans. Finite conductance is an illustrative value.
H=1e-4; Hrows=[]; maxledger=0.; maxuni=0.
for N in (1,4,16,64,128):
    ell=L/N; edge=kT*A/ell; M=H*np.eye(N)
    for j in range(N):
        v=np.zeros(N);v[j]+=1;v[(j+1)%N]-=1;M+=edge*np.outer(v,v)
    for local in (False,True):
        loads=np.zeros(N)
        if local: loads[0]+=Q0/2;loads[1%N]+=Q0/2
        else: loads[:]=Q0/N
        y=np.linalg.solve(M,loads); maxledger=max(maxledger,abs(H*y.sum()/Q0-1))
        if not local: maxuni=max(maxuni,float(np.max(abs(y-Q0/(N*H)))))
        # Reconstruct exact temperature profile in each span. For uniform source,
        # maximize the quadratic over x; for localized source, max at endpoint or midpoint.
        peaks=[]
        for j in range(N):
            a=y[j];b=y[(j+1)%N]
            if local:
                peaks.append(max(a,b,(a+b)/2+Q0*ell/(4*kT*A) if j==0 else (a+b)/2))
            else:
                amp=Q0*ell*ell/(2*L*kT*A);z=np.clip(.5+(b-a)/(2*amp),0,1);peaks.append(a+(b-a)*z+amp*z*(1-z))
        bound=Q0/H+Q0*ell/(4*kT*A) if local else Q0/(N*H)+Q0*L/(8*kT*A*N*N)
        assert max(peaks)<=bound*(1+1e-10)
        Hrows.append(dict(N=N,contact_W_K=H,local=local,peak_K=float(max(peaks)),bound_K=bound))
heat=dict(thermal_conductivity_W_mK=kT,one_anchor_uniform_K=Q0*L/(8*kT*A),one_anchor_local_K=Q0*L/(4*kT*A),counts=heatrows,finite_contact=Hrows,ledger_max=maxledger,uniform_node_error_K=maxuni)
# Joint heat-path, finite-contact and Kerr-budget optimization, perfect recovery.
# Uniform deposited heat and chosen finite conductance only. All bounds are
# mathematical in this reduced model; numerical search is not interval arithmetic.
Hp=2*math.pi*h*fp*kp; Hm=2*math.pi*h*f*gi; Lp=fp/f*kp; xmax=inp['loaded_cap_Hz']-gi

def joint(anchor_count,shift_budget):
    Ncap=min(inp['Np_cap'],shift_budget/kn)
    cap=min(Q,1/(1/(anchor_count*H)+L/(8*kT*A*anchor_count**2)))
    def at(x):
        gamma=gi+x;z=(gamma**2/4+d*d)/g0**2
        Hs=2*math.pi*h*fs*ks*z;Ls=fs/f*ks*z
        candidates=[eps,(cap-Hp*Ncap)/(Hs+Hm*Ncap),cap*math.sqrt(Lp)/(math.sqrt(Ls*(Hm*cap+Hp*Hs))+Hs*math.sqrt(Lp))]
        arr=[]
        for r in candidates:
            if r<=0 or r>eps or cap<=Hs*r:continue
            N=min(Ncap,(cap-Hs*r)/(Hp+Hm*r));D=gamma+Ls/N+Lp/r
            arr.append(dict(x=x,r=r,N=N,D=D,eta=x/D,heat=Hs*r+(Hp+Hm*r)*N,pout=2*math.pi*h*f*x*r*N))
        return min(arr,key=lambda v:v['D'])
    a,b=at(0),at(xmax);best=b;heap=[(-xmax/a['D'],0.,xmax,a,b)];count=2
    while -heap[0][0]>best['eta']*(1+2e-5):
        _,l,u,lo,hi=heapq.heappop(heap);m=(l+u)/2;mid=at(m);count+=1
        if mid['eta']>best['eta']:best=mid
        heapq.heappush(heap,(-m/lo['D'],l,m,lo,mid));heapq.heappush(heap,(-u/mid['D'],m,u,mid,hi))
        if count>200000:raise RuntimeError('search cap')
    return dict(anchors=anchor_count,contact_W_K=H,uniform_heat_cap_W=cap,shift_budget_Hz=shift_budget if math.isfinite(shift_budget) else None,lower_float=best['eta'],upper_float=-heap[0][0],evaluations=count,point=best,peak_temperature_K=best['heat']*(1/(anchor_count*H)+L/(8*kT*A*anchor_count**2)))
jointrows=[joint(N,b) for N in (16,32,72) for b in (1e8,math.inf)]
# Finite spectral band with lossy Markov advancement and terminal recovery.
# For fixed N, front-load shifts, and take all success probabilities at their upper limit.
# The final step can be smaller. Intermediate failure light is lost in this model.
def finite_band(lam_nm,p,rec):
    floor=c/(lam_nm*1e-9); budget=fs-floor; assert budget>0 and 0<p<=1
    count=math.ceil(budget/f); best=None; shift=0.; acoustic=0.; surv=1.
    for j in range(1,count+1):
        step=min(f,budget-shift); shift+=step;surv*=p;acoustic+=surv*step
        end=fs-shift; den=(fs-end)+end*(1-rec*surv) # stable energy difference
        eta=acoustic/den
        row=dict(stages=j,gross=acoustic/fs,net=eta,terminal_survival=surv,end_Hz=end,terminal_lambda_nm=c/end*1e9)
        if best is None or eta>best['net']:best=row
    return dict(max_lambda_nm=lam_nm,p=p,recovery=rec,full_stages=count,best=best,full=row)
p0=.99/(1-(1-.99-1e-4)); bands=[]; target=[]
for lm in (1600.,1800.,2000.):
    for p in (p0,.99999,.999999,1.):
        for rec in (1.,.9999): bands.append(finite_band(lm,p,rec))
    for rec in (1.,.9999):
        for eta in (.99,.999):
            at1=finite_band(lm,1.,rec)['best']['net']
            target.append(dict(max_lambda_nm=lm,recovery=rec,target=eta,max_at_unit_success=at1,required_p=brentq(lambda p:finite_band(lm,p,rec)['best']['net']-eta,.9,1,xtol=1e-15) if at1>=eta else None))
# Vector torsional exact sector u_phi=r theta(z), isotropic circular cylinder,
# Kelvin-Voigt shear constant. No actual ring to torsion coupler claimed.
mu=mat['mu_GPa']*1e9;rho=mat['rho_kg_m3'];visc=mat['eta_mu_Pas'];om=2*math.pi*f;vs=math.sqrt(mu/rho);muc=mu-1j*om*visc; kt=om*np.sqrt(rho/muc); l99=-math.log(.99)/(2*kt.imag)
# Exact same-radius material-interface transformer with normalized real torque impedances.
# Lossy layer is NOT substituted for actual geometry; no assumption that a step in radius is reflectionless.
Z0=1.; Z1=2.; Z2=4.; theta=math.pi/2
T=np.array([[math.cos(theta),1j*math.sin(theta)/Z1],[1j*Z1*math.sin(theta),math.cos(theta)]])
rr,tt=np.linalg.solve(np.column_stack((T@np.array([1,-Z0]),-np.array([1,Z2]))),-T@np.array([1,Z0]))
torsion=dict(shear_speed_m_s=vs,lossless_quarter_wave_nm=vs/(4*f)*1e9,complex_k_m_inv=[kt.real,kt.imag],power_survival_99_length_um=l99*1e6,normalized_R=abs(rr)**2,normalized_T=Z2/Z0*abs(tt)**2,ledger=abs(abs(rr)**2+Z2/Z0*abs(tt)**2-1))
# Robust relaxed derivative test with deterministic synthetic matrices; NOT actual DFT data.
rng=np.random.default_rng(20261212); maxratio_p=maxratio_c=0.; examples=100
for _ in range(examples):
    a=rng.normal(size=(12,12));H0=a.T@a+2*np.eye(12);m0=eigvalsh(H0)[0];B0=rng.normal(size=(12,6));Y0=rng.normal(size=(9,12));S0=rng.normal(size=(9,6));C0=rng.normal(size=(6,6));C0=(C0+C0.T)/2
    dh=rng.normal(size=(12,12));dh=(dh+dh.T)/2;dh*=.2*m0/np.linalg.norm(dh,2);db=.02*rng.normal(size=B0.shape);dy=.01*rng.normal(size=Y0.shape);ds=.01*rng.normal(size=S0.shape);dc=.01*rng.normal(size=C0.shape);dc=(dc+dc.T)/2
    X0=np.linalg.solve(H0,B0);X=np.linalg.solve(H0+dh,B0+db);m=m0-np.linalg.norm(dh,2);ex=(np.linalg.norm(db,2)+np.linalg.norm(dh,2)*np.linalg.norm(X0,2))/m
    ep=np.linalg.norm(ds,2)+np.linalg.norm(dy,2)*np.linalg.norm(X0,2)+np.linalg.norm(Y0+dy,2)*ex
    ec=np.linalg.norm(dc,2)+np.linalg.norm(db,2)*np.linalg.norm(X0,2)+np.linalg.norm(B0+db,2)*ex
    p_err=np.linalg.norm(S0+ds-(Y0+dy)@X-(S0-Y0@X0),2);c_err=np.linalg.norm(C0+dc-(B0+db).T@X-(C0-B0.T@X0),2)
    maxratio_p=max(maxratio_p,p_err/ep);maxratio_c=max(maxratio_c,c_err/ec)
    assert p_err<=ep and c_err<=ec
out=dict(scope='R07 exact reduced-model formulas and floating sensitivity checks, not a complete device.',environment=dict(python=sys.version,numpy=np.__version__,platform=platform.platform()),kerr=kerr,kerr_budget=rows,thermal=heat,joint_thermal_kerr=jointrows,cascade=bands,cascade_inverse=target,torsion=torsion,material_uncertainty=dict(synthetic_cases=examples,max_error_to_bound_photoelastic=maxratio_p,max_error_to_bound_elastic=maxratio_c))
(P/'data/r07_results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print(json.dumps(out,indent=2,allow_nan=False))
# Design plot and schematic, not fabrication CAD.
fig,ax=plt.subplots(figsize=(6.8,3.4)); Ns=np.geomspace(1,20000,400);ax.loglog(Ns,Q0*L/(8*kT*A*Ns**2),label='Uniform absorption, ideal anchors');ax.loglog(Ns,Q0*L/(4*kT*A*Ns),label='Single localized heat source');ax.axhline(1,color='0.4',ls='--',label='1 K design budget');ax.set(xlabel='Number of ideal heat anchors',ylabel='Peak temperature rise (K)',title='R07 thermal path sensitivity (R06 heat load)');ax.grid(True,which='both',alpha=.18);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(P/'figures/r07_thermal.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(7.3,4.5));ax.set_xlim(0,10);ax.set_ylim(0,6);ax.axis('off');ax.add_patch(Circle((3.0,3.0),1.62,fill=False,lw=7,ec='#637c99'));ax.add_patch(Circle((3.0,3.0),1.62,fill=False,lw=1.2,ec='#193d5d'))
for ang in np.linspace(0,2*np.pi,16,endpoint=False):
    a=np.array([3.,3.])+1.62*np.array([np.cos(ang),np.sin(ang)]);b=np.array([3.,3.])+1.91*np.array([np.cos(ang),np.sin(ang)]);ax.plot([a[0],b[0]],[a[1],b[1]],color='#22967d',lw=2)
ax.text(3,3.22,'Silica ring',ha='center',weight='bold');ax.text(3,2.85,'R = 2.981 mm',ha='center');ax.text(3,2.53,'3 × 2 µm section',ha='center',fontsize=9)
ax.plot([.6,5.5],[4.84,4.84],lw=4,color='#316ca8');ax.text(.6,5.12,'Optical bus / frequency-selective recovery',fontsize=9)
ax.add_patch(FancyArrowPatch((4.62,3),(7.2,3),arrowstyle='-|>',mutation_scale=17,lw=2,color='#a85c16'));ax.text(5.0,3.22,'Local launch',fontsize=9)
ax.add_patch(Rectangle((7.1,2.62),2.2,.76,fc='#e8bc88',ec='#a85c16'));ax.text(8.2,3.62,'Vector guide',ha='center',weight='bold',fontsize=9);ax.text(8.2,2.27,'Torsional benchmark only',ha='center',fontsize=8)
ax.text(.6,.65,'Green: idealized thermal contacts (number schematic).\nActual contact conductance, optical radiation, and launch overlap require a common-device solution.',fontsize=8.5)
fig.tight_layout();fig.savefig(P/'figures/r07_blueprint.pdf');fig.savefig(P/'design/r07_blueprint.svg');plt.close(fig)
