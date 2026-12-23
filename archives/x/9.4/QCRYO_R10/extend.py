#!/usr/bin/env python3
"""R02 reference circuits and exact-model formulas; floating-point evaluations, not device data."""
from pathlib import Path
import numpy as np, json, csv
from scipy.optimize import brentq
from scipy.linalg import expm
from scipy.special import ndtr
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent; F=P/'figures'; F.mkdir(exist_ok=True)
H=6.62607015e-34; K=1.380649e-23; tw=2*np.pi
fq=5e9; fr=6.5e9; kap=tw*8e6; chi=-tw*1.4880952380952384e6; ncap=8; eta=.45
Cr=.48971e-12; Cqr=9.042e-15; Cq=86.819e-15; R0=50.; Ln=8e-9; Rn=.025; Cn=1/((tw*fq)**2*Ln)
def ztrap(f,f0=fq):
    w=tw*np.asarray(f); return Rn+1j*Ln*(w-(tw*f0)**2/w)
def zload(f,f0=fq,filtered=True):
    z=ztrap(f,f0); return R0*z/(R0+z) if filtered else R0+0j*np.asarray(f)
def yp(f,cp,f0=fq,filtered=True): return 1/(zload(f,f0,filtered)+1/(1j*tw*np.asarray(f)*cp))
cp=brentq(lambda c:yp(fr,c*1e-15).real-kap*Cr,1,100,xtol=1e-12)*1e-15
cp0=brentq(lambda c:yp(fr,c*1e-15,filtered=False).real-kap*Cr,1,100,xtol=1e-12)*1e-15
# Same Cr effective modal target in both circuits; ground capacitor subtracts Cqr and Cp.
def synth(c,filtered):
    cg=Cr-Cqr-c; lr=1/(tw*fr*(tw*fr*(cg+Cqr)+yp(fr,c,filtered=filtered).imag)); return cg,lr
cg,lr=synth(cp,True); cg0,lr0=synth(cp0,False)
def yrr(f,cp,cg,lr,f0=fq,filtered=True):
    w=tw*np.asarray(f); return 1j*(w*(cg+Cqr)-1/(w*lr))+yp(f,cp,f0,filtered)
def decay(f,cp,cg,lr,f0=fq,filtered=True):
    return (tw*np.asarray(f)*Cqr)**2*np.real(1/yrr(f,cp,cg,lr,f0,filtered))/Cq
fs=np.linspace(4.99e9,5.01e9,10001)
# Rigorous conservative bound by triangle inequality, f in [4.99,5.01] GHz, f0 fixed 5 GHz.
fl,fh=fs[[0,-1]]; wl,wh=tw*fl,tw*fh; xx=Ln*max(abs(wl-(tw*fq)**2/wl),abs(wh-(tw*fq)**2/wh)); zmax=np.hypot(Rn,xx); xcmin=1/(wh*cp); xmax=1/(wl*cp)
Gmax=(Rn+xx**2/R0)/(xcmin-zmax)**2
# B_rr negative: bound |B_rr| >= 1/(wh Lr) - wh(Cg+Cqr) - 1/(xcmin-zmax).
Bmin=1/(wh*lr)-wh*(cg+Cqr)-1/(xcmin-zmax)
assert Bmin>0 and xcmin>zmax
ratebound=(wh*Cqr)**2*Gmax/(Cq*Bmin**2)
base=kap*(125e6/1.5e9)**2
# Relative to the actual unfiltered comparison circuit across the band.
G0min=R0/(R0**2+(1/(wl*cp0))**2); G0max=R0/(R0**2+(1/(wh*cp0))**2)
B0max=max(abs(wl*(cg0+Cqr)-1/(wl*lr0)),abs(wh*(cg0+Cqr)-1/(wh*lr0)))+1/(1/(wh*cp0))
base_lower=(wl*Cqr)**2*G0min/(Cq*(G0max**2+B0max**2))
ratio=ratebound/base_lower
# Readout waveforms: exact exponential integral of |delta alpha|^2 exp(i omega t).
def integ(z,t):
    return t if abs(z*t)<1e-14 else np.expm1(z*t)/z

def gram(tp,m=12,spacing=100e6):
    tail=8/kap; s=np.sqrt(ncap*kap)/2; lm=np.array([kap/2-1j*chi,kap/2+1j*chi]); a=np.sqrt(kap)*s/lm*np.array([1.,-1.]);
    c=np.r_[a.sum(),-a]; z=np.r_[0j,-lm]; ct=a*(-np.expm1(-lm*tp)); zt=-lm
    def J(c,z,t,w): return sum(ci.conjugate()*cj*integ(zi.conjugate()+zj+1j*w,t) for ci,zi in zip(c,z) for cj,zj in zip(c,z))
    def I(w): return kap*(J(c,z,tp,w)+np.exp(1j*w*tp)*J(ct,zt,tail,w))
    D=I(0).real; vals=[I(tw*spacing*j).real/D for j in range(m)]; G=np.array([[vals[abs(i-j)] for j in range(m)] for i in range(m)]); row=np.max(np.sum(abs(G-np.eye(m)),axis=1)); lam=1-row; assert lam>0
    return D,G,lam,tail

def bath(T1,cryo=False):
    ni=1/np.expm1(H*fq/(K*.02)); ne=.000275037146167383 if cryo else .00039830611547712083; gamma=tw*100; gi=1/T1-gamma; assert gi>=0
    return gi*(1+ni)+gamma*(1+ne),gi*ni+gamma*ne

def read(tp,T1,m=12):
    D,G,lam,tail=gram(tp,m); dn,up=bath(T1); p=ndtr(-np.sqrt(eta*D*lam)); j=-np.expm1(-max(dn,up)*(tp+tail)); return dict(pulse_ns=tp*1e9,window_ns=(tp+tail)*1e9,D=D,lambda_lower=lam,lambda_numeric=float(np.linalg.eigvalsh(G)[0]),gauss=float(p),jump=float(j),isolated_bit_bound=float(min(1,p+j)),group_bit_bound=float(min(1,p+m*j)),word_bound=float(min(1,m*(p+j))))
reads=[dict(T1_us=T*1e6,**read(t*1e-9,T)) for T in [100e-6,1e-3] for t in np.arange(150,551,5)]; best100=min([x for x in reads if x['T1_us']==100],key=lambda x:x['word_bound']); best1000=min([x for x in reads if x['T1_us']==1000],key=lambda x:x['word_bound']); r200=read(200e-9,100e-6); r250=read(250e-9,1e-3)
# 2Q exact Lindblad calculation in stipulated computational Hamiltonian, not a coupler extraction.
I2=np.eye(2); I4=np.eye(4); Z=np.diag([1.,-1.]); a=np.array([[0,1],[0,0.]]); zz=np.kron(Z,Z); phi=150e-6

def dissip(A):
    M=A.conj().T@A; return np.kron(A.conj(),A)-.5*(np.kron(I4,M)+np.kron(M.T,I4))
def twoq(t,T1=100e-6):
    J=np.pi/t; hh=J*zz/4; U=expm(-1j*hh*t); down,up=bath(T1); L=-1j*(np.kron(I4,hh)-np.kron(hh.T,I4));
    for A,B in [(a,I2),(I2,a)]:
        v=np.kron(A,B); L+=down*dissip(v)+up*dissip(v.conj().T)
    for v in [np.kron(Z,I2),np.kron(I2,Z)]: L+=1/(2*phi)*dissip(v)
    S=expm(t*L); E=np.kron(U.T,U.conj().T)@S; avg=(np.trace(E).real+4)/20; bound=2*t*(down+up+1/(2*phi)); return dict(ns=t*1e9,J_MHz=J/tw/1e6,avg_error=1-avg,diamond_half_upper=bound,trace_residual=float(np.max(abs(np.eye(4).reshape(-1,order='F')@S-np.eye(4).reshape(-1,order='F')))))
gates=[twoq(t*1e-9) for t in [25,38,50,80,100]]
# Stage proof: uniform additive loads within a box and linear passive cooling response.
old=json.loads((P/'results.json').read_text()); caps=np.array([40,1.35,.01,200e-6,14e-6]); out={}
for name in ['best_room','best_cryo']:
    q=np.array(old[name]['Q']); slack=.8*caps-q; out[name]={'slack_W':slack.tolist(),'uniform_multiplicative_slack':float(min(.8*caps/q-1)),'min_independent_cooling_factor':float(max(q/(.8*caps)))}
# 43 cryo qubits, four readout groups, six upper digital groups; lower bound ignores active RF.
q43=.05+43*.023+6*.0012+4*(3*.0012+.010)
# Exact integer topology caps (independent of pulse duration).
nroom=max(n for n in range(1,78) if n+3*((n+11)//12)<=77)
ncryo=max(n for n in range(1,100) if .05+n*.023+((n+7)//8)*.0012+((n+11)//12)*(.010+3*.0012)<=1.08)
# Optional extra broadcast coupler lines: reference 4x4x3 module, seven matching colors.
# Reuse R01 stage allocations; all active coupler power is still an unknown nonnegative vector.
N=48; nr=4; nc=48; nb=7; stages=np.array([45,4.2,.9,.1,.02]); line=np.array([.068,.0012,7e-6,.6e-6,.019e-6]); out_line=np.array([.068,.0012,7e-6,.41e-6,.036e-6]); fixed=np.array([1.,.05,.0005,10e-6,1e-6]);
def active(P,att):
    q=np.zeros(5); v=P
    for j,i in reversed(list(enumerate([1,3,4]))): q[i]+=(att[j]-1)*v; v*=att[j]
    return q,v
oldg=old['best_room']['source_drive']/np.prod([100.,100.,1000.])/60/1e6
# 265 ns readout with otherwise identical pointer-drive parameters (narrowband fr convention).
Pr=N*2e5*H*fr*(ncap*kap/4)*265e-9; Pg=N*1e6*oldg; Ppump=nr*10**((-65-30)/10)
qg,_=active(Pg,[100.,100.,1000.]); qr,_=active(Pr,[100.,100.,1000.]); qp,_=active(Ppump,[100.,100.,10.]);
qmod=fixed+(nc+nb)*line+nr*(2*line+out_line)+qg+qr+qp; qmod[1]+=nr*.010; qmod[4]+=Pg+Pr+Ppump
mod=dict(N=N,ports=nc+nb+3*nr,matching_layers=7,round_ns=80+7*25+best1000['window_ns'],Q_base_W=qmod.tolist(),additional_stage_heat_budget_W=(.8*caps-qmod).tolist(),wall_base_W=10700+500+1000+300+5*(nc+nb)+15*nr,word_union_48=min(1,4*best1000['word_bound']))
# Exact robust stage corners, 5% load inflation and 5% available capacity reduction.
robust={}
for name in ['best_room','best_cryo']:
    q=np.array(old[name]['Q']); robust[name]={'minimum_slack_W':float(min(.8*.95*caps-1.05*q)), 'all_stages_pass':bool(np.all(1.05*q<=.8*.95*caps))}
res={'filter':dict(L_nH=Ln*1e9,C_pF=Cn*1e12,R_ohm=Rn,Cport_fF=cp*1e15,Cground_pF=cg*1e12,Lread_nH=lr*1e9,unfiltered_Cport_fF=cp0*1e15,unfiltered_Lread_nH=lr0*1e9,read_conductance_S=float(yp(fr,cp).real),rate_bound=ratebound,baseline_R01=base,atten_vs_R01_dB=10*np.log10(base/ratebound),unfiltered_lower=base_lower,atten_vs_actual_lower_dB=-10*np.log10(ratio),sample_max=float(max(decay(fs,cp,cg,lr))),band_MHz=[4990,5010],Bmin=Bmin,Gmax=Gmax), 'readout':dict(R01_200ns=r200,best100=best100,best1000=best1000,example250ns_1ms=r250),'twoq':gates,'thermal':out,'module48':mod,'robust_5pct':robust,'capacity':dict(room_upper=nroom,cryo_upper=ncryo,cryo_43_min_W=q43)}
assert ratebound<1000 and ratio<10**(-25.43/10) and r200['isolated_bit_bound']<.01 and best1000['word_bound']<.01 and nroom==60 and ncryo==42
(P/'extension_results.json').write_text(json.dumps(res,indent=2))
for name,rows in [('joint_readout.csv',reads),('twoqubit.csv',gates)]:
    with (P/name).open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
plt.figure(figsize=(6.5,3.1)); f=np.linspace(4.8e9,5.2e9,2001); plt.semilogy(f/1e9,decay(f,cp,cg,lr),label='Notch network');plt.semilogy(f/1e9,decay(f,cp0,cg0,lr0,filtered=False),label='Unfiltered comparator');plt.axhline(1000,ls='--',c='gray',label='Rate allocation');plt.axvspan(4.99,5.01,alpha=.14);plt.xlabel('Frequency (GHz)');plt.ylabel('Conductance-derived rate (1/s)');plt.legend(fontsize=8);plt.tight_layout();plt.savefig(F/'r02_filter.pdf');plt.close()
plt.figure(figsize=(6.5,3.1));
for T in [100,1000]:
    r=[x for x in reads if x['T1_us']==T];plt.semilogy([x['pulse_ns'] for x in r],[x['word_bound'] for x in r],label=f'T1 = {T} us')
plt.axhline(.01,ls='--',c='gray');plt.xlabel('Probe duration (ns)');plt.ylabel('12-bit word-error upper bound');plt.legend();plt.tight_layout();plt.savefig(F/'r02_joint.pdf');plt.close()
(P/'purcell_reference.cir').write_text(f'''* R02: linear lumped one-port notch, no full-wave or qubit gate claim\nVdrive src 0 AC 1\nRdrive src d 50\nCdrive d q 0.0332f\nCq q 0 77.7436f\nLj q 0 10.651n\nCqr q r 9.042f\nCr r 0 {cg:.12g}\nLr r 0 {lr:.12g}\nCport r out {cp:.12g}\nRport out 0 50\nLn out nt {Ln:.12g}\nCn nt nr {Cn:.12g}\nRn nr 0 {Rn:.12g}\n.ac lin 4001 4G 8G\n.end\n''')
print(json.dumps(res,indent=2))
