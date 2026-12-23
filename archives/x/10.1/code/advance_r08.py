"""R08: finite optical ports, exact rational local triad certificate, shared layered support benchmark.
No sample DFT, full open ring solve, or measured efficiency. Analytic/numerical local computation only.
"""
import math, json, pathlib, platform, sys, heapq
from fractions import Fraction as F
from itertools import permutations
import numpy as np
from scipy.optimize import brentq, differential_evolution
import scipy
import mpmath as mp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
P=pathlib.Path(__file__).resolve().parents[1]
r6=json.loads((P/'data/r06_results.json').read_text());r7=json.loads((P/'data/r07_results.json').read_text());r3=json.loads((P/'data/r03_results.json').read_text());i=r6['inputs'];o=r6['rows'][0];geo=r3['geometry'];mat=r3['material']; h=6.62607015e-34;c=299792458.;fs=i['fs_Hz'];f=i['f_Hz'];fp=fs-f;R=geo['R_um']*1e-6;w=geo['width_um']*1e-6;t=geo['height_um']*1e-6;L=2*math.pi*R;A=w*t;gi=i['gamma_i_Hz'];ks=i['ks_Hz'];kp=i['kp_Hz'];g=i['g0_Hz'];delta=i['delta_Hz'];Q=o['heat_W'];N=o['Np'];x=o['x_Hz'];r=o['r'];B=r*N
# measured optical dispersion fit at 20 C, not an uncertainty enclosure
SB=[.6961663,.4079426,.8974794];SC=np.array([.0684043,.1162414,9.896161])**2
def ind(lam_um):return math.sqrt(1+sum(b*lam_um**2/(lam_um**2-d) for b,d in zip(SB,SC)))
lam=c/fs*1e6;n=ind(lam);dn=-sum(b*lam*d/(lam*lam-d)**2 for b,d in zip(SB,SC))/n;ng=n-lam*dn;FSR=c/(ng*L);fsr_old=c/(mat['n']*L)
# Signed net flux and exact matched/capped port powers. Rates in Hz; photon flux 2pi*rate*occupation.
def ports(N,r,x,cap_s,cap_p,rs,rp,aux=0.):
    ga=gi+x; z=(ga**2/4+delta**2)/g**2; ns=r*z;nb=r*N
    js=ks*ns+ga*nb;jp=kp*N-ga*nb
    def one(J,nn,cap,freq):
        e=min(abs(J)/nn,cap)
        if e==0:return dict(rate=0.,inc=0.,out=0.,net=0.)
        return dict(rate=e,inc=2*math.pi*h*freq*(J+e*nn)**2/(4*e*nn),out=2*math.pi*h*freq*(J-e*nn)**2/(4*e*nn),net=2*math.pi*h*freq*J)
    s=one(js,ns,cap_s,fs);p=one(jp,N,cap_p,fp);pa=2*math.pi*h*f*x*nb;heat=2*math.pi*h*(fs*ks*ns+fp*kp*N+f*gi*nb);inc=s['inc']+p['inc'];out=s['out']+p['out'];net=pa+heat+(1-rs)*s['out']+(1-rp)*p['out']+aux
    ledger=abs((inc-out)-(pa+heat))/max(inc,out,pa+heat)
    return dict(N=N,r=r,x_Hz=x,ns=ns,nb=nb,signal=s,pump=p,acoustic_W=pa,heat_W=heat,net_W=net,eta_net=pa/net,eta_gross=pa/inc,ledger_relative=ledger,signal_reflected_fraction=s['out']/s['inc'],auxiliary_W=aux,signal_recovery=rs,pump_recovery=rp)
rows=[]
for frac in [None,1.,.1,.01]:
 for rec in [1.,.9999999,.999999,.99999]:
    a=ports(N,r,x,math.inf if frac is None else frac*FSR,math.inf if frac is None else frac*FSR,rec,rec);a['cap_fraction_FSR']=frac;rows.append(a)
# Exact rational Routh verification at decimal-rational inherited point, quotient by free phase.
# Frequencies scaled by MHz. Reference scaled occupations real. We use exact complex pair algebra via rational real linear map.
def rat(x):return F(str(x))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[0],-a[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def conj(a):return (a[0],-a[1])
def scl(a,b):return (a[0]*b,a[1]*b)
def div(a,b):return scl(mul(a,conj(b)),1/(b[0]**2+b[1]**2))
def matmul(a,b):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def routh(M):
    # Faddeev-LeVerrier exact charpoly and Routh array; no zero pivots in these cases
    m=len(M);E=[[F(j==k) for k in range(m)] for j in range(m)];C=[F(1)];Z=E
    for k in range(1,m+1):
        Z=matmul(M,Z);a=-sum(Z[j][j] for j in range(m))/k;C.append(a);Z=[[Z[j][l]+a*E[j][l] for l in range(m)] for j in range(m)]
    cols=(m+2)//2;T=[C[::2]+[F(0)]*(cols-len(C[::2])),C[1::2]+[F(0)]*(cols-len(C[1::2]))]
    for k in range(2,m+1):
        a,b=T[-2:];assert b[0];T.append([(b[0]*a[j+1]-a[0]*b[j+1])/b[0] for j in range(cols-1)]+[F(0)])
    return C,[a[0] for a in T]
def stability(N,r,x,cap):
    N=rat(N);r=rat(r);x=rat(x)/10**6;gm=rat(gi)/10**6;km=rat(ks)/10**6;dm=rat(delta)/10**6;gm0=rat(g)/10**6
    a=((gm+x)/2,dm);C=div((gm0**2*N,F(0)),a);ke=min(km+2*C[0],rat(cap)/10**6) if cap!=math.inf else km+2*C[0];d_s=-C[1];S=((km+ke)/2,d_s);Pp=scl(a,r)
    cols=[]
    for j in range(5):
        ds=(F(j==0),F(j==1));dp=(F(j==2),F(j==3));dz=F(j==4)
        Fb=mul(a,add(add(ds,conj(dp)),(-dz,F(0))))
        Fs=add(neg(mul(S,ds)),neg(mul(C,add(dp,(dz,F(0))))))
        Fp=add(mul(Pp,add(add(ds,(dz,F(0))),neg(dp))),(F(0),Fb[1]))
        cols.append([Fs[0],Fs[1],Fp[0],Fp[1],Fb[0]])
    M=list(map(list,zip(*cols))); poly,piv=routh(M); Mf=np.array(M,float);ev=np.linalg.eigvals(Mf);return dict(signal_external_Hz=float(ke*10**6),exact_routh_positive=all(v>0 for v in piv),routh_first_column_exact=[str(v) for v in piv],routh_first_column_float=list(map(float,piv)),charpoly_exact=[str(v) for v in poly],jacobian_MHz_exact=[[str(v) for v in row] for row in M],eig_MHz=[[float(a.real),float(a.imag)] for a in ev],max_real_MHz=float(ev.real.max()))
stab=[dict(cap_fraction_FSR=fr,**stability(N,r,x,math.inf if fr is None else fr*FSR)) for fr in [None,1.,.1,.01]]
# Optimize cap/return scenario, same triad, assumed R07 72 contacts/1K uniform heat.
thermalcap=next(q['uniform_heat_cap_W'] for q in r7['joint_thermal_kerr'] if q['anchors']==72 and q['shift_budget_Hz'] is None)
# Exact occupation minimization and analytic rectangular global upper bounds.
# Pump external cap inactive across the full rectangle in these scenarios.
cap=.1*FSR;xcap=i['loaded_cap_Hz']-gi;rmax=i['occupation_ratio_cap'];Ncap=i['Np_cap'];W=fs/f;Wp=fp/f
Hp=2*math.pi*h*fp*kp;Hm=2*math.pi*h*f*gi
assert max(kp, (gi+xcap)*rmax-kp)<cap

def zval(x):return ((gi+x)**2/4+delta**2)/g**2

def Nlimit(z,r):return min(Ncap,(thermalcap-2*math.pi*h*fs*ks*z*r)/(Hp+Hm*r))

def vminimum(A,gamma,K,vmax):
    if K==0:return vmax
    vstar=math.sqrt((A+K*(ks-cap)**2)/(K*gamma**2))
    return min(vmax,vstar)

def Dsignal(v,A,gamma,K):return W*(A+K*max(ks+gamma*v-cap,0.)**2)/v

def Dpump(r,gamma,rec):return Wp*(kp+(1-rec)*max(gamma*r-kp,0.))/r

def solve_case(rec,aux):
    K=(1-rec)/(4*cap);auxscale=aux/(2*math.pi*h*fs)
    def at(x,r):
        z=zval(x);Nmax=Nlimit(z,r)
        if r<=0 or Nmax<=0:return None
        A=ks+auxscale/(r*z);v=vminimum(A,gi+x,K,Nmax/z);return ports(v*z,r,x,cap,cap,rec,rec,aux)
    def upper(a,b,l,u):
        zlo=zval(a);zhi=zval(b);nm=Nlimit(zlo,l)
        if nm<=0:return 0.
        A=ks+auxscale/(u*zhi);v=vminimum(A,gi+a,K,nm/zlo)
        return b/(gi+a+Dsignal(v,A,gi+a,K)+Dpump(u,gi+a,rec))
    # Fast deterministic numerical lower-bound search, then verify full rectangle by branch-and-bound.
    def obj(v):
        a=at(10**v[0],10**v[1]);return 1. if a is None else -a['eta_net']
    sol=differential_evolution(obj,[(4,math.log10(xcap)),(-6,math.log10(rmax))],seed=813,maxiter=100,popsize=9,tol=1e-9,polish=True)
    best=at(10**sol.x[0],10**sol.x[1]);he=[(-upper(0,xcap,0,rmax),0.,xcap,0.,rmax)];count=0
    while -he[0][0]>best['eta_net']*(1+3e-4) and count<120000:
        _,a,b,l,u=heapq.heappop(he);m=(a+b)/2;j=(l+u)/2
        bx=[(a,m,l,u),(m,b,l,u)];br=[(a,b,l,j),(a,b,j,u)];ux=[upper(*c) for c in bx];ur=[upper(*c) for c in br]
        # choose most effective splitting, tie-break by normalized width to ensure both dimensions resolve
        if max(ux)<max(ur)*(1-1e-12) or (abs(max(ux)-max(ur))<=1e-12 and (b-a)/xcap>=(u-l)/rmax):cells,bounds=bx,ux
        else:cells,bounds=br,ur
        for cell,up in zip(cells,bounds):
            aa,bb,ll,uu=cell
            for xx,rr in [((aa+bb)/2,(ll+uu)/2),(bb,uu)]:
                val=at(xx,rr)
                if val is not None and val['eta_net']>best['eta_net']:best=val
            if up>best['eta_net']:heapq.heappush(he,(-up,*cell))
        count+=1
        if not he:break
    up=max(best['eta_net'],-he[0][0]) if he else best['eta_net']
    best.update(cap_fraction_FSR=.1,numeric_search_success=bool(sol.success),nfev=sol.nfev,analytic_upper_evaluated_float=up,relative_bracket_gap=up/best['eta_net']-1,subdivisions=count)
    return best
opt=[solve_case(rec,aux) for rec in [1.,.9999999,.999999,.99999] for aux in [0.,1e-6]]
# Distributed ideal sink along ring: -K T''+H' T=q, periodic. Exact kernel maximum.
# Shared local silica/air/CaF2/silica stratified geometry; CaF2 n from linear interpolation of public manufacturer table.
n2=1.4275+(lam-1.25)/(1.65-1.25)*(1.4256-1.4275);kt=9.71;rho2=3180.;mu2=33.7e9;K=1.3*A;k0=2*math.pi*fs/c
# bound slab root with semi-infinite CaF2: top air, bottom CaF2; no lateral confinement.
def phi(ne):
    q=k0*math.sqrt(n*n-ne*ne);at=k0*math.sqrt(ne*ne-1);ab=k0*math.sqrt(ne*ne-n2*n2);return q*t-math.atan2(at,q)-math.atan2(ab,q)
nguid=brentq(phi,n2+1e-12,n-1e-12);beta0=k0*nguid;alpha=k0*math.sqrt(nguid**2-n2*n2)
mp.mp.dps=65
# Outgoing pole of finite CaF2 barrier over silica substrate; normalized b=beta/k0, branch chosen by continuity.
mn,mn2,mk,mt=map(mp.mpf,map(str,[n,n2,k0,t]))
def pole(thick):
    md=mp.mpf(str(thick));
    def equation(b):
        q=mp.sqrt(mn**2-b*b);qa=1j*mp.sqrt(b*b-1);qb=1j*mp.sqrt(b*b-mn2**2);rt=(q-qa)/(q+qa);r12=(q-qb)/(q+qb);e=mp.exp(2j*mk*qb*md);rb=r12*(1-e)/(1-r12*r12*e);return rt*rb*mp.exp(2j*mk*q*mt)-1
    b=mp.findroot(equation,(mp.mpc(nguid,1e-8),mp.mpc(nguid+1e-5,1e-8)),tol=mp.mpf('1e-57'),maxsteps=100);assert b.imag>=0;return b,float(abs(equation(b)))
# finite-difference guided group index, material dispersion silica; CaF2 piecewise interpolation at both points.
def beta_at(freq):
    ll=c/freq*1e6;nn=ind(ll);nc=1.4275+(ll-1.25)/.4*(1.4256-1.4275);kk=2*math.pi*freq/c
    def fun(ne):
        q=kk*math.sqrt(nn*nn-ne*ne);return q*t-math.atan2(kk*math.sqrt(ne*ne-1),q)-math.atan2(kk*math.sqrt(ne*ne-nc*nc),q)
    return kk*brentq(fun,nc+1e-12,nn-1e-12)
vg=2*math.pi*2e9/(beta_at(fs+1e9)-beta_at(fs-1e9))
# SH incidence in same plane layered stack, exact axis-aligned cubic CaF2 shear sector.
rho=mat['rho_kg_m3'];mu=mat['mu_GPa']*1e9
# use inherited measured-model shear speed from R07 torsion
vs=r7['torsion']['shear_speed_m_s'] if 'shear_speed_m_s' in r7['torsion'] else 3765.8755
assert abs(mu/(rho*vs**2)-1)<1e-10;qz=33999/R;omega=2*math.pi*f;v2=math.sqrt(mu2/rho2);q1=math.sqrt((omega/vs)**2-qz**2);q2=math.sqrt((omega/v2)**2-qz**2);Z1=mu*q1;Z2=mu2*q2;fac=(Z1**2-Z2**2)**2/(4*Z1**2*Z2**2)
support=[]
for um in [5,10,15,20,30,40,50,60,80,100]:
    d=um*1e-6;b,res=pole(d);rad=float(b.imag)*k0*vg/math.pi;H=kt*w/d;ell=math.sqrt(K/H);peak=Q/(2*math.sqrt(K*H)*math.tanh(L/(2*ell)));unif=Q/(H*L);Tsh=1/(1+fac*math.sin(q2*d)**2)
    support.append(dict(cladding_um=um,complex_neff=[str(b.real),str(b.imag)],pole_residual=res,radiation_linewidth_Hz_approx=rad,attenuation_per_m=float(2*b.imag*mk),Hprime_W_mK=H,uniform_rise_K=unif,localized_peak_K=peak,SH_power_transmission=Tsh))
# Constructive SH Bragg backing beneath the optical spacer. Identical tangential wave vector
# in all layers; lossless axis-aligned scalar SH sector, not a full elastic band gap.
# Layer order core / CaF2 spacer / [silica, CaF2]^N / silica substrate.
d1=math.pi/(2*q1);d2=math.pi/(2*q2);spacer=45e-6
# stable reflection recursion for scalar waves: fields and normal traction (SH) or derivative (TE).
def sh_scatter(freq,periods,dsp):
    om=2*math.pi*freq;qq1=math.sqrt((om/vs)**2-qz*qz);qq2=math.sqrt((om/v2)**2-qz*qz);zz1=mu*qq1;zz2=mu2*qq2
    layers=[(qq2,zz2,dsp)]+[(qq,zz,dd) for _ in range(periods) for qq,zz,dd in [(qq1,zz1,d1),(qq2,zz2,d2)]]
    # direct 2x2 flux transfer, adequate here (N<=32, relative residual tracked).
    M=np.eye(2,dtype=complex);Zref=zz1
    for qq,zz,dd in layers:
        co=math.cos(qq*dd);si=math.sin(qq*dd);m=np.array([[co,1j*si*Zref/zz],[1j*si*zz/Zref,co]])
        M=m@M
    rr,tt=np.linalg.solve(np.column_stack((M@np.array([1.,-1.]),-np.array([1.,1.]))),-M@np.array([1.,1.]))
    return abs(tt)**2,abs(rr)**2,abs(abs(tt)**2+abs(rr)**2-1)
def stack_pole(periods,dsp):
    def equation(b):
        q=mp.sqrt(mn*mn-b*b);qa=1j*mp.sqrt(b*b-1);qb=1j*mp.sqrt(b*b-mn2*mn2);rt=(q-qa)/(q+qa)
        layers=[(qb,mp.mpf(str(dsp)))]+[(v,mp.mpf(str(dd))) for _ in range(periods) for v,dd in [(q,d1),(qb,d2)]]
        refl=mp.mpc(0);nextq=q
        for v,dd in reversed(layers):
            ri=(v-nextq)/(v+nextq);refl=(ri+refl)/(1+ri*refl)*mp.exp(2j*mk*v*dd);nextq=v
        ri=(q-nextq)/(q+nextq);rb=(ri+refl)/(1+ri*refl)
        return rt*rb*mp.exp(2j*mk*q*mt)-1
    b=mp.findroot(equation,(mp.mpc(nguid,1e-9),mp.mpc(nguid+1e-6,1e-9)),tol=mp.mpf('1e-57'),maxsteps=100);assert b.imag>=0
    return float(b.imag)*k0*vg/math.pi,float(abs(equation(b)))
# sweep finite mirror, use exact passive lossless scattering as a candidate; no angular/other-mode guarantee.
mirror=[]
for periods in [0,8,16,24,32]:
    T,Rf,bal=sh_scatter(f,periods,spacer);band=[sh_scatter(f+df,periods,spacer) for df in np.linspace(-25e6,25e6,201)];rad,err=stack_pole(periods,spacer)
    thermal_resistance_area=spacer/kt+periods*(d1/1.3+d2/kt);H=w/thermal_resistance_area;ell=math.sqrt(K/H)
    mirror.append(dict(periods=periods,spacer_um=spacer*1e6,layer_silica_nm=d1*1e9,layer_CaF2_nm=d2*1e9,total_stack_um=(spacer+periods*(d1+d2))*1e6,SH_T_center=T,SH_R_center=Rf,max_sampled_SH_T_50MHz=max(z[0] for z in band),max_sampled_flux_residual=max(z[2] for z in band),optical_radiation_linewidth_Hz_approx=rad,optical_pole_residual=err,uniform_rise_K=Q/(H*L),localized_peak_K=Q/(2*math.sqrt(K*H)*math.tanh(L/(2*ell)))))

# Closed-form quarter-wave check at center, arbitrary optical-spacer acoustic phase.
rr=Z2/Z1
for a in mirror:
    Nper=a['periods'];phase=q2*spacer
    exact=4/((rr**Nper+rr**(-Nper))**2*math.cos(phase)**2+(rr**(Nper+1)+rr**(-Nper-1))**2*math.sin(phase)**2)
    a['SH_center_formula']=exact;a['SH_center_exact_upper']=1/math.cosh(Nper*math.log(rr))**2
    assert abs(a['SH_T_center']/exact-1)<1e-8
# Gaussian distributed heat source; strict analytic tail estimate for periodic Fourier sum.
Nper=32;H=w/(spacer/kt+Nper*(d1/1.3+d2/kt));ms=np.arange(1,50001,dtype=float);qq=ms/R
# tail bound from sum_{m>N}1/m^2 <= 1/N, with monotone Gaussian factor

def gaussian_peak(sig):
    v=Q/L*(1/H+2*np.sum(np.exp(-.5*(sig*qq)**2)/(K*qq**2+H)))
    tail=2*Q/L*(R**2/K)*math.exp(-.5*(sig*(len(ms)+1)/R)**2)/len(ms)
    return float(v),float(tail)
root=brentq(lambda u:sum(gaussian_peak(u*1e-6))-1,1,100);v20,t20=gaussian_peak(20e-6)
gaus=dict(Fourier_modes=len(ms),sigma_for_1K_um_float=root,peak_20um_K=v20,tail_20um_K=t20,log_tail_20um_K=math.log(2*Q/L*R**2/K/len(ms))-.5*(20e-6*(len(ms)+1)/R)**2)
# Recovery and auxiliary operating budget for baseline 0.1 FSR cap.
base=next(a for a in rows if a['cap_fraction_FSR']==.1 and a['signal_recovery']==1.)
auxgate=[]
for target in [.4,.45,.48,.5,.99]:
    margin=base['acoustic_W']/target-base['acoustic_W']-base['heat_W']; pout=base['signal']['out']+base['pump']['out'];rec_loss=1e-6*pout
    auxgate.append(dict(target=target,available_aux_at_perfect_recovery_W=margin,available_aux_at_1ppm_loss_W=margin-rec_loss,min_common_recovery_if_no_aux=None if margin<0 else max(0.,1-margin/pout)))
# Empirical optical-elastic coefficient values from NBS TN993 Table 10, not 1550nm sample intervals.
# Isotropic map p:S=p12 tr(S) I+(p11-p12)S, exact orthogonal spectral decomposition.
pe=[]
for lm,p11,p12,e11,e12 in [(.6328,.120,.269,.001,.001),(1.15,.136,.281,.002,.003),(3.39,.154,.283,.001,.001)]:
    pe.append(dict(wavelength_um=lm,p11=p11,p12=p12,reported_sd_p11=e11,reported_sd_p12=e12,hydrostatic_eigenvalue=p11+2*p12,deviatoric_eigenvalue=p11-p12,box_operator_error=max(e11+2*e12,e11+e12)))
res=dict(scope=__doc__,environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__,platform=platform.platform()),optical_dispersion=dict(lambda_um=lam,n=n,group_n=ng,FSR_Hz=FSR,old_FSR_Hz=fsr_old,ring_phase_neff=17000*c/(L*fs),signal_detuning_Hz=g*g*N*delta/((gi+x)**2/4+delta**2)),ports=rows,stability=stab,optimization=opt,thermalcap_W=thermalcap,support=dict(silica_n=n,CaF2_n_interpolated=n2,guided_neff=nguid,cladding_decay_m_inv=alpha,group_speed_m_s=vg,silica_shear_m_s=vs,CaF2_shear_m_s=v2,SH_min_transmission=1/(1+fac),SH_qz_m_inv=qz,rows=support),mirror=mirror,gaussian_heat=gaus,auxiliary_gate=auxgate,photoelastic=pe)
(P/'data/r08_results.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
# Compact blueprint and sensitivity plot.
fig,ax=plt.subplots(figsize=(7.2,4.5));ax.set_xlim(0,10);ax.set_ylim(0,6);ax.axis('off');ax.add_patch(Rectangle((1,3.4),4,1,fc='#90bce3',ec='#245a8b'));ax.text(3,3.9,'Silica optical core, 2 µm',ha='center',fontsize=10);ax.add_patch(Rectangle((1,1.5),4,1.9,fc='#d7e6c2',ec='#57773d'));ax.text(3,2.47,'CaF₂ thermal barrier\n5–100 µm sweep',ha='center',fontsize=10);ax.add_patch(Rectangle((1,.9),4,.6,fc='#c2c4c7',ec='#64666a'));ax.text(3,1.16,'Silica substrate / ideal sink',ha='center',fontsize=9);ax.text(3,4.6,'Air',ha='center',fontsize=10);ax.annotate('Optical guided direction',xy=(4.7,4.05),xytext=(5.5,5.15),arrowprops=dict(arrowstyle='->'),fontsize=9);ax.annotate('SH leakage into substrate',xy=(3.8,1.7),xytext=(5.5,3.0),arrowprops=dict(arrowstyle='->',color='#a85c16'),fontsize=9);ax.annotate('Heat removal',xy=(1.5,1.4),xytext=(5.5,1.8),arrowprops=dict(arrowstyle='->',color='#57773d'),fontsize=9);ax.text(.65,.25,'Shared planar benchmark only; not a certified ring section or acoustic isolation design.',fontsize=8);fig.tight_layout();fig.savefig(P/'figures/r08_support.pdf');fig.savefig(P/'design/r08_support.svg');plt.close(fig)
fig,ax=plt.subplots(figsize=(7.2,4.2));ax.semilogy([z['cladding_um'] for z in support],[z['radiation_linewidth_Hz_approx'] for z in support],'o-',label='Optical radiation linewidth (slab estimate)');ax.axhline(1,ls='--',color='gray',label='1 Hz reference');ax.set(xlabel='CaF₂ barrier thickness (µm)',ylabel='Estimated radiation linewidth (Hz)',title='Finite-barrier outgoing slab pole');ax.grid(True,which='both',alpha=.2);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(P/'figures/r08_radiation.pdf');plt.close(fig)

fig,ax=plt.subplots(figsize=(7.2,4.6));ax.set_xlim(0,10);ax.set_ylim(0,6);ax.axis('off');ax.add_patch(Rectangle((.8,4.3),4.5,.65,fc='#90bce3',ec='#245a8b'));ax.text(3.05,4.6,'Silica core, 2 µm',ha='center',fontsize=9);ax.add_patch(Rectangle((.8,2.6),4.5,1.7,fc='#d7e6c2',ec='#57773d'));ax.text(3.05,3.47,'CaF₂ spacer, 45 µm',ha='center',fontsize=9)
for j in range(12):ax.add_patch(Rectangle((.8,1.05+j*1.55/12),4.5,1.55/12,fc=['#90bce3','#d7e6c2'][j%2],ec='white',lw=.4))
ax.add_patch(Rectangle((.8,.5),4.5,.55,fc='#c2c4c7',ec='#64666a'));ax.text(3.05,.76,'Silica substrate / ideal sink',ha='center',fontsize=8);ax.text(3.05,5.2,'Air',ha='center');ax.annotate('Acoustic Bragg backing\n(up to 32 periods; not to scale)',xy=(5.25,1.8),xytext=(5.6,2.5),arrowprops=dict(arrowstyle='->'),fontsize=9);ax.annotate('Heat removal',xy=(2.2,.55),xytext=(5.6,.9),arrowprops=dict(arrowstyle='->',color='#57773d'),fontsize=9);ax.text(.8,.1,'Planar TE and SH sectors only. Ring junction and other elastic modes remain open.',fontsize=8);fig.tight_layout();fig.savefig(P/'figures/r08_mirror.pdf');fig.savefig(P/'design/r08_mirror.svg');plt.close(fig)
