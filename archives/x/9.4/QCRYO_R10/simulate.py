#!/usr/bin/env python3
"""Reduced-order quantum, microwave, and thermal co-design. SI unless noted."""
import numpy as np, csv, json, itertools, math
from scipy.integrate import solve_ivp, trapezoid
from scipy.special import ndtr
from pathlib import Path
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent; F=ROOT/'figures'; F.mkdir(exist_ok=True)
H=6.62607015e-34; KB=1.380649e-23; C=299792458.; TAU=2*np.pi
fq=5e9; fr=6.5e9; anh=-TAU*250e6; g=TAU*125e6; delta=TAU*(fq-fr); chi=g*g*anh/(delta*(delta+anh)); kap=TAU*8e6; eta=.45; ncap=8.; gam=TAU*100; T1=100e-6; Tphi=150e-6; rg=1e6; rr=2e5
stages=np.array([45,4.2,.9,.1,.02]); caps=np.array([40,1.35,.010,200e-6,14e-6]); budget=.8*caps
# Upper reported uncertainty endpoints from Krinner et al. v1 Table 2; not confidence bounds.
line=np.array([.068,.0012,7e-6,.6e-6,.019e-6]); out=np.array([.068,.0012,7e-6,.41e-6,.036e-6]); upper=line.copy(); upper[2:]=0; lower=line.copy(); lower[:2]=0
fixed=np.array([1.,.05,.0005,10e-6,1e-6]); att=np.array([100.,100.,1000.]); att_idx=[1,3,4]; pumpatt=np.array([100.,100.,10.]); pump=10**((-65-30)/10)
def nB(f,T): return 1/np.expm1(H*f/(KB*T))
def noise(f,cryo=False):
    n=nB(f,4.2 if cryo else 300.)
    for j in (range(1,3) if cryo else range(3)):
        a=att[j]; n=n/a+(1-1/a)*nB(f,stages[att_idx[j]])
    return n
def rates(f,cryo=False):
    ni=nB(f,.02); ne=noise(f,cryo); gi=1/T1-gam
    return gi*(1+ni)+gam*(1+ne),gi*ni+gam*ne
# 3-level Lindblad channel, columns ordered by column-stacking.
a=np.diag(np.sqrt([1.,2.]),1).astype(complex); num=a.conj().T@a; eye=np.eye(3); X=a+a.conj().T; Y=1j*(a.conj().T-a); target=np.array([[0,-1j],[-1j,0]])
def envelope(t,d):
    sig=d/6; z=(t-d/2)/sig; return np.exp(-z*z/2),-z/sig*np.exp(-z*z/2)
def pulse(d,b):
    t=np.linspace(0,d,4001); e,de=envelope(t,d); amp=np.pi/trapezoid(e,t); om=amp*e; q=b*amp*de/anh
    return amp,H*fq*trapezoid(om*om+q*q,t)/(4*gam),H*fq*np.max(om*om+q*q)/(4*gam)
def superop(A):
    M=A.conj().T@A; return np.kron(A.conj(),A)-.5*(np.kron(eye,M)+np.kron(M.T,eye))
def gate(d,b,cryo=False,tol=2e-9):
    amp,E,peak=pulse(d,b); down,up=rates(fq,cryo); L=down*superop(a)+up*superop(a.conj().T)+2/Tphi*superop(num)
    cols=[0,1,3,4]; init=np.eye(9,dtype=complex)[:,cols]; Hd=anh*np.diag([0.,0.,1.])
    def rhs(x,y):
        e,de=envelope(x*d,d); hh=Hd+amp*(e*X+b*de/anh*Y)/2
        K=-1j*(np.kron(eye,hh)-np.kron(hh.T,eye))+L
        return (d*K@y.reshape(9,4)).ravel()
    R=solve_ivp(rhs,[0,1],init.ravel(),rtol=tol,atol=tol/100,method='DOP853').y[:,-1].reshape(9,4)
    s=0j; ent=0j; tr=0.; leak=0.
    for z,(i,j) in enumerate([(0,0),(1,0),(0,1),(1,1)]):
        rho=R[:,z].reshape(3,3,order='F'); A=target.conj().T@rho[:2,:2]@target
        ent+=A[i,j]
        if i==j: s+=np.trace(A); tr=max(tr,abs(np.trace(rho)-1)); leak+=rho[2,2].real/2
    return dict(ns=round(d*1e9),b=b,cryo=cryo,error=1-((s+ent)/6).real,leak=leak,trace_error=float(tr),energy=E,peak=peak)
def spectator(d,b,df,tol=2e-8):
    amp,_,_=pulse(d,b); H0=np.diag([0.,TAU*df,2*TAU*df+anh]);
    def rhs(x,y):
        e,de=envelope(x*d,d); hh=H0+amp*(e*X+b*de/anh*Y)/2
        return (-1j*d*hh@y.reshape(3,2)).ravel()
    u=solve_ivp(rhs,[0,1],eye[:,:2].astype(complex).ravel(),method='DOP853',rtol=tol,atol=tol/100).y[:,-1].reshape(3,2)
    u=np.diag(np.exp(1j*np.diag(H0)*d))@u; A=u[:2,:]; return max(0.,1-(np.trace(A.conj().T@A).real+abs(np.trace(A))**2)/6)
def readout(us,steps=3001):
    tp=us*1e-6; tail=8/kap; t=np.linspace(0,tp+tail,steps); s=np.sqrt(ncap*kap)/2; al=[]
    for z in [-1,1]:
        lam=kap/2+1j*z*chi; ar=np.sqrt(kap)*s*(-np.expm1(-lam*np.minimum(t,tp)))/lam; al.append(ar*np.exp(-lam*np.maximum(t-tp,0)))
    D=kap*trapezoid(abs(al[0]-al[1])**2,t); Dres=abs(al[0][-1]-al[1][-1])**2
    err=float(ndtr(-np.sqrt(eta*D))); dn,up=rates(fq); jump=-np.expm1(-max(dn,up)*(tp+tail))
    return dict(us=us,total_us=(tp+tail)*1e6,D=D,Dres=Dres,error=err,jump=float(jump),bound=min(1.,err+jump),energy=H*fr*s*s*tp,peak=H*fr*s*s,photons=s*s*tp,nmax=float(max(np.max(abs(z)**2) for z in al)))
def active(P,cryo=False,aa=att):
    q=np.zeros(5); v=P
    for j in reversed(range(1 if cryo else 0,3)):
        q[att_idx[j]]+=(aa[j]-1)*v; v*=aa[j]
    return q,v
# Lossless transmission-line section between 50-ohm reference ports.
def em(f,z=52,l=.02,eps=6.):
    th=TAU*f*l*np.sqrt(eps)/C; aa=np.cos(th); bb=1j*z*np.sin(th); cc=1j*np.sin(th)/z; dd=aa
    den=aa+bb/50+cc*50+dd; return (aa+bb/50-cc*50-dd)/den,2/den
gates=[gate(d*1e-9,b,c) for c,d,b in itertools.product([False,True],[24,32,40,48,64,80],[-1.,0.,1.])]
# Distinct 300 MHz spaced frequencies, 4 max in a 1 GHz band; no CMOS multiplexing extrapolation.
for G in gates:
    G['spectator']={'1':0.}
    if not G['cryo'] and G['error']<=.001:
        ss=[max(spectator(G['ns']*1e-9,G['b'],s*k*300e6) for s in [-1,1]) for k in [1,2,3]]
        G['spectator'].update({'2':ss[0],'3':max(ss[:2]),'4':max(ss)})
reads=[readout(t) for t in [.20,.25,.30,.35,.40,.45,.50,.60,.70,.80]]
def candidate(N,mc,mr,G,R):
    cryo=G['cryo']; nc=math.ceil(N/mc); nr=math.ceil(N/mr); digital=math.ceil(nc/8) if cryo else 0
    if mc*rg*G['ns']*1e-9>1 or rr*R['total_us']*1e-6>1: return None
    if G['error']>.001 or R['bound']>.01 or G['spectator'][str(mc)]>.01: return None
    ports=(digital if cryo else nc)+3*nr
    if ports>77: return None
    Pq=N*rg*G['energy']; Pr=N*rr*R['energy']; qg,sg=active(Pq,cryo); qr,sr=active(Pr); qp,sp=active(nr*pump,False,pumpatt)
    gain=np.prod(att[1:] if cryo else att)
    if G['peak']*gain > (10**(-4.8) if cryo else .010): return None
    if R['peak']*mr*mr*np.prod(att)>.010: return None # worst coherent peak across tones
    Q=fixed+(nc*lower+digital*upper if cryo else nc*line)+nr*(2*line+out)+qg+qr+qp
    Q[1]+=nr*.010+(nc*.023 if cryo else 0)
    Q[4]+=Pq+Pr+nr*pump # allocate all residual microwave power here as conservative load
    if np.any(Q>budget): return None
    warm=300+(2*digital if cryo else 5*nc)+15*nr
    supply=(nc*.023+sg)/.8 if cryo else 0.
    W=10700+500+1000+warm+supply
    ex=float(np.dot(Q,300/stages-1)); return dict(N=N,mc=mc,mr=mr,nc=nc,nr=nr,ports=ports,cryo=cryo,gate_ns=G['ns'],b=G['b'],gate_error=G['error'],spectator=G['spectator'][str(mc)],read_us=R['us'],read_bound=R['bound'],read_total_us=R['total_us'],Q=Q.tolist(),wall=W,exergy=ex,wall_per_qubit=W/N,energy_per_gate_and_read_rate=W/(N*(rg+rr)),source_drive=sg,source_read=sr,source_pump=sp)
opts=[]; checks=0
for G in gates:
    if G['error']>.001: continue
    for R in reads:
        if R['bound']>.01: continue
        for mc in ([1] if G['cryo'] else [1,2,3,4]):
            for mr in range(1,13):
                lo,hi=0,513
                while hi-lo>1:
                    mid=(hi+lo)//2; checks+=1
                    if candidate(mid,mc,mr,G,R) is None: hi=mid
                    else: lo=mid
                if lo: opts.append(candidate(lo,mc,mr,G,R))
assert opts
key=lambda x:(-x['N'],x['wall_per_qubit'],x['read_total_us'],x['gate_error'],x['gate_ns'],x['b'])
opts.sort(key=key); best=opts[0]; bestc=next((x for x in opts if x['cryo']),None); bestr=next((x for x in opts if not x['cryo']),None)
for x in opts:
    gg=next(G for G in gates if G['cryo']==x['cryo'] and G['ns']==x['gate_ns'] and G['b']==x['b']); r=next(R for R in reads if R['us']==x['read_us']); assert candidate(x['N'],x['mc'],x['mr'],gg,r); assert x['N']==512 or candidate(x['N']+1,x['mc'],x['mr'],gg,r) is None
G=next(G for G in gates if G['cryo']==best['cryo'] and G['ns']==best['gate_ns'] and G['b']==best['b']); R=next(R for R in reads if R['us']==best['read_us']); fine=gate(G['ns']*1e-9,G['b'],G['cryo'],2e-11); rf=readout(R['us'],24001)
f=np.linspace(4e9,8e9,1201); s11,s21=em(f); emerr=float(max(abs(abs(s11)**2+abs(s21)**2-1)))
assert emerr<1e-12 and abs(G['error']-fine['error'])<1e-6 and abs(R['D']-rf['D'])<1e-3 and max(g['trace_error'] for g in gates)<1e-8
for c in [False,True]:
    q,p=active(1e-12,c); assert abs(q.sum()+1e-12-p)<1e-18
for r in reads: assert r['D'] <= 4*r['photons']+1e-6 and r['nmax'] <= ncap+1e-8
res=dict(best=best,best_cryo=bestc,best_room=bestr,gate_fine_delta=abs(G['error']-fine['error']),read_D_fine_delta=abs(R['D']-rf['D']),em_passivity_residual=emerr,gate_trace_max=max(g['trace_error'] for g in gates),checks=checks,feasible_designs=len(opts),chi_MHz=chi/TAU/1e6,ncrit=delta**2/(4*g*g),n_5GHz_room=noise(fq),n_5GHz_cryo=noise(fq,True),n_4p5_room=noise(4.5e9),n_4p5_cryo=noise(4.5e9,True),thermal_p_20mK=1/(1+np.exp(H*fq/(KB*.02))),effective_p_room=rates(fq)[1]/sum(rates(fq)),effective_p_cryo=rates(fq,True)[1]/sum(rates(fq,True)),ring_radius_mm=C/(TAU*fr*np.sqrt(6))*1e3, readout_lorentzian_cross=1/np.sqrt(1+(2*100e6/8e6)**2))
(ROOT/'results.json').write_text(json.dumps(res,indent=2))
def csvwrite(name,rows):
    with (ROOT/name).open('w',newline='') as o:
        w=csv.DictWriter(o,fieldnames=list(rows[0])); w.writeheader(); w.writerows([{k:json.dumps(v) if isinstance(v,(dict,list)) else v for k,v in row.items()} for row in rows])
csvwrite('gate_sweep.csv',gates); csvwrite('readout_sweep.csv',reads); csvwrite('design_frontier.csv',opts)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':130})
def save(name): plt.tight_layout(); plt.savefig(F/(name+'.pdf'),bbox_inches='tight'); plt.close()
plt.figure(figsize=(6.5,3.2))
for b in [-1.,0.,1.]:
    z=[g for g in gates if not g['cryo'] and g['b']==b]; plt.semilogy([g['ns'] for g in z],[g['error'] for g in z],'-o',label=f'DRAG coefficient {b:g}')
plt.axhline(.001,ls='--',c='gray'); plt.xlabel('Gate duration (ns)'); plt.ylabel('Average gate infidelity'); plt.legend(fontsize=8); plt.grid(alpha=.2); save('gate')
plt.figure(figsize=(6.5,3.2)); plt.semilogy([r['total_us'] for r in reads],[r['error'] for r in reads],'-o',label='Gaussian discrimination'); plt.semilogy([r['total_us'] for r in reads],[r['bound'] for r in reads],'-s',label='Jump-penalized bound'); plt.axhline(.01,ls='--',c='gray'); plt.xlabel('Readout + ringdown (us)'); plt.ylabel('Error'); plt.legend(); plt.grid(alpha=.2); save('readout')
plt.figure(figsize=(6.5,3.2)); plt.plot(f/1e9,20*np.log10(abs(s21)),label='S21 (lossless segment)'); plt.plot(f/1e9,20*np.log10(np.maximum(abs(s11),1e-12)),label='S11'); plt.xlabel('Frequency (GHz)'); plt.ylabel('Magnitude (dB)'); plt.ylim(-80,2); plt.legend(); plt.grid(alpha=.2); save('em')
plt.figure(figsize=(6.5,3.2)); x=np.arange(5)
for z,off,lab in [(bestr,-.18,'Room drive'),(bestc,.18,'4.2 K CMOS')]:
    if z: plt.bar(x+off,np.array(z['Q'])/caps,.36,label=lab)
plt.axhline(.8,ls='--',c='gray',label='Design cap'); plt.xticks(x,['45 K','4.2 K','0.9 K','100 mK','20 mK']); plt.ylabel('Fraction of nominal capacity'); plt.legend(fontsize=8); save('thermal')
plt.figure(figsize=(6.5,3.2))
for c in [False,True]:
    z=[x for x in opts if x['cryo']==c]; plt.scatter([x['N'] for x in z],[x['wall_per_qubit'] for x in z],s=8,alpha=.3,label='4.2 K CMOS' if c else 'Room drive')
plt.yscale('log'); plt.xlabel('Feasible maximum qubits per design'); plt.ylabel('Wall power / qubit (W)'); plt.legend(); plt.grid(alpha=.2); save('frontier')
print(json.dumps(res,indent=2))
