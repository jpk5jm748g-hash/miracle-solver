"""R06 finite-triad global search, exact half-space vector radiation checks and cascade. No external solver or physical-device simulation."""
import pathlib, json, math, heapq, platform, sys
import numpy as np
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch
P=pathlib.Path(__file__).resolve().parents[1]
p=json.loads((P/'data/r04_phase.json').read_text())[-1]
f=p['beat_Hz']; fs=p['carrier_Hz']; fp=fs-f; g=p['g0_Hz']; gi=p['gamma_i_modal_Hz']; delta=abs(p['detuning_Hz']); h=6.62607015e-34
ks=1e6; kp=1.; eps=.01; Q=1e-4; ncap=(.05*f/g)**2; xmax=.05*f-gi; W=fp/f
Hp=2*np.pi*h*fp*kp; Hm=2*np.pi*h*f*gi; Lp=W*kp
assert xmax>0

def fixed(x,rec):
    gam=gi+x; z=(gam*gam/4+delta*delta)/g**2
    Ls=fs/f*ks*z; Hs=2*np.pi*h*fs*ks*z
    rmax=min(eps,Q/Hs); kink=kp/gam
    cross=(Q-Hp*ncap)/(Hs+Hm*ncap)
    B=Ls*(Hm*Q+Hp*Hs)
    cand=[rmax,kink,cross]
    for d in [Lp,rec*Lp]:
        cand.append(Q*math.sqrt(d)/(math.sqrt(B)+Hs*math.sqrt(d)))
    def ev(r):
        if not 0<r<=eps or Q-Hs*r<=0: return None
        npump=min(ncap,(Q-Hs*r)/(Hp+Hm*r))
        den=gam+Ls/npump+Lp/r+(1-rec)*W*max(0,gam-kp/r)
        return dict(D=den,eta=x/den,r=r,Np=npump,Nb=r*npump,Ns=r*z,G_Hz=g*math.sqrt(npump),x_Hz=x,heat_W=Hs*r+(Hp+Hm*r)*npump,recovery=rec,loaded_Hz=gam)
    vals=[ev(r) for r in cand if r<=rmax]
    return min((v for v in vals if v is not None),key=lambda v:v['D'])

def global_search(rec,relative=2e-5):
    # Monotone minimum denominator: every candidate's feasible domain shrinks with x,
    # and its objective increases. Thus x_hi / D(x_lo) bounds each entire interval.
    a=fixed(0,rec); b=fixed(xmax,rec); best=max([a,b],key=lambda z:z['eta']); heap=[(-xmax/a['D'],0.,xmax,a,b)]; count=2
    while -heap[0][0]>best['eta']*(1+relative):
        neg,l,u,L,U=heapq.heappop(heap); m=(l+u)/2; M=fixed(m,rec); count+=1
        if M['eta']>best['eta']:best=M
        heapq.heappush(heap,(-m/L['D'],l,m,L,M));heapq.heappush(heap,(-u/M['D'],m,u,M,U))
        if count>200000: raise RuntimeError('search cap')
    best=dict(best);best['upper_float']=-heap[0][0];best['evaluations']=count
    return best
rows=[global_search(r) for r in (1.,.9999999,.999999,.99999,.9999,.99)]
for row in rows:
    assert row['heat_W']<=Q*(1+1e-12) and row['G_Hz']<=.05*f*(1+1e-12) and row['r']<=eps
    x=row['x_Hz']; gamma=gi+x; npump=row['Np']; nb=row['Nb']; ns=row['Ns']; rs=nb*gamma
    Pnet=h*(fs*ks*ns+fp*kp*npump+f*gamma*nb+(1-row['recovery'])*fp*max(0,rs-kp*npump))*2*np.pi
    row['output_W']=2*np.pi*h*f*x*nb;row['ledger_relative']=abs(row['output_W']/Pnet-row['eta'])/row['eta']
# Relax the heat constraint. The denominator decreases in r and N,
# so set r=eps, N=ncap. In this scenario gamma_i>kp/eps and the
# recovery kink is always active. D=A*x^2+B*x+C; exact x*=sqrt(C/A).
assert gi>kp/eps
A=fs/f*ks/(4*g*g*ncap)
for row in rows:
    rec=row['recovery']; B=2*A*gi+1+(1-rec)*W
    C=A*(gi*gi+4*delta*delta)+gi+Lp/eps+(1-rec)*W*(gi-kp/eps)
    x=min(xmax,math.sqrt(C/A)); gam=gi+x; z=(gam*gam/4+delta*delta)/g**2
    heat=2*np.pi*h*(fs*ks*eps*z+fp*kp*ncap+f*gi*eps*ncap)
    row['heat_relaxed_exact_formula']=dict(x_Hz=x,eta=x/(A*x*x+B*x+C),heat_W=heat,feasible=heat<=Q)
# Compare closed fixed-load minimizer to independent log grid and local bounded refinement.
# Tests are floating point only.
rng=np.random.default_rng(20261211); maxviol=0.
for _ in range(200):
    x=rng.uniform(0,xmax); rec=rng.uniform(.9,1); best=fixed(x,rec)
    gam=gi+x; z=(gam*gam/4+delta*delta)/g**2; Hs=2*np.pi*h*fs*ks*z; Ls=fs/f*ks*z
    rr=np.geomspace(min(eps,Q/Hs)*1e-12,min(eps,Q/Hs)*(1-1e-12),3000)
    N=np.minimum(ncap,(Q-Hs*rr)/(Hp+Hm*rr)); den=gam+Ls/N+Lp/rr+(1-rec)*W*np.maximum(0,gam-kp/rr)
    maxviol=max(maxviol,max(0,best['D']/den.min()-1))
# Maxwell and elastic half-space exact outgoing modal symbols, dimensionless test only.
maxem=maxel=maxflux=0.; minem=minel=0.; cases=0
for q in np.linspace(.01,3,400):
    # units omega=1, mu_em=1, k=1; rotate transverse wavevector to x.
    k=np.sqrt(1-q*q+0j); Y=np.diag([1/k,k]); em=(Y+Y.conj().T)/2
    minem=min(minem,np.linalg.eigvalsh(em).min()); maxem=max(maxem,np.max(abs(np.diag(em)-np.array([1/k.real,k.real]))) if q<1 else np.max(abs(em)))
    # elastic lambda=2, shear=1, rho=4, omega=1 -> kP=1,kS=2
    kl,kt=1.,2.; zl=np.sqrt(kl*kl-q*q+0j); zt=np.sqrt(kt*kt-q*q+0j)
    U=np.column_stack(([q/kl,0,zl/kl],[zt/kt,0,-q/kt],[0,1,0])).astype(complex)
    K=np.column_stack(([q,0,zl],[q,0,zt],[q,0,zt])).astype(complex); n=np.array([0,0,1.]); T=np.empty((3,3),complex)
    for j in range(3):
        v=U[:,j]; kvec=K[:,j]; T[:,j]=1j*(2*np.dot(kvec,v)*n+kvec[2]*v+kvec*v[2])
    D=T@np.linalg.inv(U); F=(D-D.conj().T)/(2j); minel=min(minel,np.linalg.eigvalsh(F).min())
    weights=np.diag([4*zl.real,zt.real,zt.real]); recon=U.conj().T@F@U
    maxel=max(maxel,np.max(abs(recon-weights))); a=rng.normal(size=3)+1j*rng.normal(size=3); u=U@a; maxflux=max(maxflux,abs(np.imag(np.vdot(u,D@u))-np.vdot(a,weights@a).real)/max(1,np.vdot(a,weights@a).real));cases+=1
# Markov return cascade with per-encounter p success, loss l, and return survival R.
# fixed 11 GHz shift bound using exact geometric sum; positive residual retained as supremum.
N=int(fs//f); rem=fs-N*f

def cascade(p):
    return (f*p*(-math.expm1(N*math.log(p)))/(1-p)+rem*p**(N+1))/fs if p<1 else 1.
cas=[]
for p,l,R in [(0.99,0,1),(0.99,1e-4,1),(0.99,1e-4,.9999),(.9,1e-3,.9999)]:
    pe=p/(1-R*(1-p-l));cas.append(dict(p=p,loss=l,return_survival=R,effective=pe,energy_bound=cascade(pe)))
result=dict(scope='Finite RWA triad, prescribed heat and rate caps; dimensionless homogeneous vector half-space; classical Markov return. No physical certification.',environment=dict(python=sys.version,numpy=np.__version__,platform=platform.platform()),inputs=dict(f_Hz=f,fs_Hz=fs,g0_Hz=g,gamma_i_Hz=gi,delta_Hz=delta,ks_Hz=ks,kp_Hz=kp,heat_W=Q,Np_cap=ncap,loaded_cap_Hz=.05*f,occupation_ratio_cap=eps),recovery_min_99=1-(1/.99-1)/W,recovery_min_999=1-(1/.999-1)/W,rows=rows,max_200_grid_violation=maxviol,vector=dict(cases=cases,max_Maxwell_flux_error=maxem,max_elastic_modal_flux_error=maxel,max_elastic_random_relative_error=maxflux,min_Maxwell_flux_eig=minem,min_elastic_flux_eig=minel),cascade=cas)
(P/'data/r06_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
# Figure 1: explicitly scoped design blueprint (not a released CAD).
fig,ax=plt.subplots(figsize=(8.6,4.6));ax.set_xlim(0,10);ax.set_ylim(0,5);ax.axis('off');ax.set_aspect('equal')
ax.add_patch(Circle((4.6,2.5),1.35,fill=False,lw=9,ec='#2b608a'));ax.text(4.6,2.5,'R04 optical ring\nlocal conversion',ha='center',va='center',fontsize=10)
def box(x,y,w,h,txt,c):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08',fc='white',ec=c,lw=1.6));ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=9)
def arrow(a,b,c):ax.annotate('',xy=b,xytext=a,arrowprops=dict(arrowstyle='->',color=c,lw=1.8))
box(.1,3.7,2.1,.65,'Signal in / return','#2b608a');box(.1,.55,2.1,.65,'Pump in / recovery','#2b608a');arrow((2.2,4),(4.0,3.8),'#2b608a');arrow((4,1.2),(2.2,.9),'#2b608a');box(6.2,3.1,1.4,.9,'Local launch\nmatching seed','#27856b');arrow((5.55,3.45),(6.2,3.55),'#27856b');box(8.05,3.1,1.7,.9,'Open acoustic\noutput guide','#27856b');arrow((7.6,3.55),(8.05,3.55),'#27856b');box(6.2,.55,3.5,.85,'Thermal node → bath\nheat-cap constraint','#b06c37');arrow((5.7,1.6),(6.2,.95),'#b06c37');ax.text(5,4.8,'Interface-control blueprint — conceptual, not fabrication CAD',ha='center',fontsize=11,weight='bold');ax.text(5,.1,'Optical recovery and heat measured at common system boundary; no independent port multiplier.',ha='center',fontsize=8)
fig.savefig(P/'figures/r06_blueprint.pdf',bbox_inches='tight');fig.savefig(P/'design/r06_blueprint.svg',bbox_inches='tight');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.7,3.6)); losses=np.logspace(-9,-2,200);ax.semilogx(losses,100/(1+W*losses),label='Lossless triad recovery ceiling');ax.scatter([1-z['recovery'] for z in rows if z['recovery']<1],[100*z['eta'] for z in rows if z['recovery']<1],label='Joint heat/rate constrained optimum');ax.set(xlabel='Unrecovered pump-output fraction',ylabel='Net energy efficiency (%)',ylim=(0,103));ax.grid(alpha=.25);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(P/'figures/r06_recovery.pdf');plt.close(fig)
