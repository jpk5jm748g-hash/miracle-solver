"""V2 analytic-model numerical examples; no external solver or experimental input."""
import json, csv
import numpy as np
from scipy.special import roots_legendre
from scipy.constants import elementary_charge as e, epsilon_0, atomic_mass, hbar, Boltzmann as kB
from scipy.optimize import minimize_scalar
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
a=.5e-9; b=.2e-9; sigma=.125e-9; m=40*atomic_mass; w0=1e14; gam=.02; Th=400.; Tc=300.
C=e**2/(epsilon_0*m*a**3*(b/a)**2*w0**2); beta=b/a; s=sigma/a

def coefficients(N,d,J):
    k=(np.arange(N)+.5)*np.pi/N
    x,y=np.meshgrid(k,k,indexing='ij'); A=np.ones_like(x); g=np.zeros_like(x)
    for i in range(-J,J+1):
        for j in range(-J,J+1):
            r=np.hypot(x+2*np.pi*i,y+2*np.pi*j)
            z=-np.expm1(-beta*r); f=np.exp(-s*s*r*r)*z/r
            A+=C*f; g+=C*.5*f*z*np.exp(-(d/a-beta)*r)
    return A.ravel(),g.ravel()

def qflux(N,d,J,nw):
    A,g=coefficients(N,d,J)
    assert np.all(A>g)
    scale=kB*(Th-Tc)*w0/a**2
    cl=scale*np.mean(gam*g*g/(2*(g*g+gam*gam*A)))
    clopt=scale*np.mean(g/(4*np.sqrt(A)))
    # Frequency integration split at the resonance region and upper tail.
    roots,weights=roots_legendre(nw)
    R=12.; q=0.; maxt=0.; lo=float(np.sqrt(np.min(A-g))); hi=float(np.sqrt(np.max(A+g)))
    edges=sorted(set([0., max(0.,lo-.2),hi+.2,R]))
    for l,r in zip(edges[:-1],edges[1:]):
        if r<=l: continue
        xs=(r+l)/2+(r-l)/2*roots; ws=(r-l)/2*weights
        for x,w in zip(xs,ws):
            tau=4*gam**2*x*x*g*g/(((A-g-x*x)**2+(gam*x)**2)*((A+g-x*x)**2+(gam*x)**2))
            maxt=max(maxt,float(tau.max()))
            E=hbar*w0*x; ratio=E*(1/np.expm1(E/(kB*Th))-1/np.expm1(E/(kB*Tc)))/(kB*(Th-Tc))
            q+=w*np.mean(tau)*ratio
    q*=scale/(2*np.pi)
    tail=scale/(2*np.pi)*64*gam**2*np.max(g*g)/(5*R**5)
    assert q<=cl*(1+1e-7) and maxt<=1+1e-10
    return dict(quantum_W_m2=float(q),classical_upper_W_m2=float(cl),mode_damping_upper_W_m2=float(clopt),sample_based_freq_tail_indicator_W_m2=float(tail),max_sample_tau=maxt,A_max=float(A.max()),g_max=float(g.max()))

def engine(V,ph):
    # Three states 0,g,e; electron tunneling and two separate bosonic baths.
    kb=kB/e; Eg=.32; muL=-.05; muR=muL+V; H=1000.; T=300.; rate=1e12
    f=lambda x:1/(1+np.exp(x/(kb*T)))
    n=lambda t:1/np.expm1(Eg/(kb*t))
    a,b=rate*f(-muL),rate*(1-f(-muL)); c,d=rate*f(Eg-muR),rate*(1-f(Eg-muR))
    uH,vH=rate*n(H),rate*(1+n(H)); uC,vC=rate*ph*n(T),rate*ph*(1+n(T)); u,v=uH+uC,vH+vC
    p=np.array([b*d+b*v+u*d, a*d+a*v+c*v, c*b+c*u+a*u]); p/=p.sum()
    Jh=p[1]*uH-p[2]*vH; Jc=p[1]*uC-p[2]*vC; JR=p[2]*d-p[0]*c; JL=p[0]*a-p[1]*b
    Qh=e*Eg*Jh; Qc=e*((-muL)*JL-(Eg-muR)*JR+Eg*Jc); work=e*V*JR
    ent=-Qh/H-Qc/T
    assert abs(JL-JR)<1e-12*rate and abs(Jh+Jc-JR)<1e-12*rate
    assert abs(Qh+Qc-work)<1e-17 and ent>=-1e-20
    return dict(V=V,phonon_rate_ratio=ph,power_W=work,hot_W=Qh,cold_W=Qc,efficiency=work/Qh if Qh>0 else None,entropy_W_K=ent,particle_current_s=JR,photon_current_s=Jh,phonon_current_s=Jc)

def main():
    gaps=[.2,.5,1.,2.,5.]; rows=[]
    for gap in gaps:
        d=gap*1e-9
        r0=qflux(24,d,2,256); r=qflux(48,d,3,512); r['gap_nm']=gap; r['relative_refinement']=abs(r['quantum_W_m2']-r0['quantum_W_m2'])/r['quantum_W_m2']; rows.append(r); print(gap,r,flush=True)
    with open(P/'atomistic.csv','w') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
    eng=[]
    for ph in [0.,.02,.1,1.,10.]:
        opt=minimize_scalar(lambda V:-engine(V,ph)['power_W'],bounds=(0,.224),method='bounded',options={'xatol':1e-13}); eng.append(engine(float(opt.x),ph))
    # Fixed-damping coupling / linewidth, exact system gap optimum benchmark.
    out={'model_parameters':dict(a_m=a,b_m=b,sigma_m=sigma,m_kg=m,omega0_rad_s=w0,gamma_over_omega0=gam,Th_K=Th,Tc_K=Tc,C_dimensionless=C),'lattice':rows,'three_state_device':eng,'validation':'Floating point quadrature/refinement; frequency tail inequality uses exact model coefficients (sample max is illustrative). Damping upper is a relaxed mode-dependent optimum. Voltage optimization is numerical.'}
    (P/'advance_results.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(eng,indent=2),flush=True)
    fig,ax=plt.subplots(figsize=(6.6,3.6)); ax.loglog(gaps,[r['quantum_W_m2'] for r in rows],'o-',label='Quantum Coulomb lattice'); ax.loglog(gaps,[r['classical_upper_W_m2'] for r in rows],'s--',label='Classical bound, fixed damping'); ax.loglog(gaps,[r['mode_damping_upper_W_m2'] for r in rows],'^:',label='Relaxed damping bound'); ax.set(xlabel='Layer-center separation (nm)',ylabel='Heat flux (W/m²)'); ax.grid(True,which='both',alpha=.25); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(P/'atomistic.png',dpi=170); plt.close(fig)
if __name__=='__main__': main()
