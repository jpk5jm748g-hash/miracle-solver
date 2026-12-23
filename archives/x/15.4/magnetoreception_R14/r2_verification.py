"""R2: exact integer quadrature enclosure; dynamic environment and axial decoder.
All new numerical conditions are synthetic, not measured CRY4 parameters."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import solve
from scipy.special import roots_legendre,eval_legendre
from pathlib import Path
import math,json,csv
from fractions import Fraction
from spin_dynamics import RP,G,field
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent

def p(x):
    z=x*x
    return (228-115*z+51*z*z-14*z**3)/(8*(9-4*z)*(z*z+4))

def certify_c2(N=65536,scale=10**12):
    # Midpoint sum of 5*p(x)*P2(x) over x in [0,1]; exact integer floor.
    # D>=160, |N'|<=518, |D'|<=608, 0<=p<=1, hence |g'|<51.
    d=2*N; d2=d*d; d4=d2*d2; d6=d4*d2; total=0
    for i in range(N):
        z=(2*i+1)**2; z2=z*z; z3=z2*z
        num=228*d6-115*z*d4+51*z2*d2-14*z3
        den=8*(9*d2-4*z)*(z2+4*d4)
        total+=(scale*5*num*(3*z-d2))//(2*d2*den)
    lower=Fraction(total,N*scale)-Fraction(51,4*N)
    upper=Fraction(total+N,N*scale)+Fraction(51,4*N)
    assert upper<0
    return lower,upper

def markov_yield(B,Q,models,pi):
    # Q columns sum zero; Q[i,j] is rate j->i.
    d2=models[0].d**2; m=len(models)
    L=np.kron(Q,np.eye(d2,dtype=complex)); rhs=np.concatenate([w*r.v for w,r in zip(pi,models)])
    for i,r in enumerate(models): L[i*d2:(i+1)*d2,i*d2:(i+1)*d2]+=r.matrix(B)
    x=solve(-L,rhs,assume_a='gen'); sr=tr=0.; min_eig=1.
    for i,r in enumerate(models):
        X=x[i*d2:(i+1)*d2].reshape((r.d,r.d),order='F')
        sr+=r.ks*np.trace(r.Q@X).real; tr+=r.kt*np.trace(r.T@X).real
        min_eig=min(min_eig,np.linalg.eigvalsh((X+X.conj().T)/2).min())
    assert abs(sr+tr-1)<1e-11 and min_eig>-1e-11
    return float(sr),float(np.linalg.norm(rhs+L@x)),float(abs(sr+tr-1))

def frame():
    t=(1+np.sqrt(5))/2
    U=np.array([[0,1,t],[0,1,-t],[1,t,0],[1,-t,0],[t,0,1],[t,0,-1.]])
    U/=np.linalg.norm(U,axis=1)[:,None]; Q=np.einsum('ia,ib->iab',U,U)-np.eye(3)/3
    return U,Q

def decode(y,a,Q):
    X=np.eye(3)/3+5/(4*a)*np.einsum('i,iab->ab',y-y.mean(),Q)
    eig,V=np.linalg.eigh(X); return X,V[:,-1]

def main():
    x,w=roots_legendre(128); c={l:float((2*l+1)/2*np.sum(w*p(x)*eval_legendre(l,x))) for l in range(0,17,2)}
    lo,hi=certify_c2(); assert float(lo)<c[2]<float(hi)
    rp=RP([(0,np.diag([0.,0.,100.]))],ks=G*50,kt=G*50)
    exacterr=max(abs(p(np.cos(t))-rp.spectral(field(50,t),G*50)) for t in np.linspace(0,np.pi,91))
    assert exacterr<1e-12
    U,Q=frame(); gram=np.einsum('iab,jab->ij',Q,Q); target=np.eye(6)*.8-np.ones((6,6))*2/15
    frameerr=float(np.max(abs(gram-target))); assert frameerr<1e-14
    # Orientation density (1+5*S*P2)/(4*pi), exact convolution; independent quadrature.
    S=.4; a=1.5*c[2]*S; z,wz=roots_legendre(120); az=np.arange(240)*2*np.pi/240
    orient=np.stack(np.broadcast_arrays(np.sqrt(1-z[:,None]**2)*np.cos(az),np.sqrt(1-z[:,None]**2)*np.sin(az),z[:,None]+0*az),axis=-1)
    wt=wz[:,None]/(2*len(az))*(1+5*S*eval_legendre(2,z[:,None])); quaderr=0.
    for t in np.linspace(0,np.pi,31):
        num=np.sum(wt*p(orient@np.array([np.sin(t),0,np.cos(t)]))); pred=c[0]+S*c[2]*eval_legendre(2,np.cos(t)); quaderr=max(quaderr,abs(num-pred))
    assert quaderr<1e-12
    # Synthetic environment: symmetric exchange vs directed cyclic exchange.
    A=[np.array([[13.,3.,-7.],[3.,32.,11.],[-7.,11.,107.]]),np.array([[62.,-15.,19.],[-15.,-30.,8.],[19.,8.,81.]]),np.array([[40.,23.,4.],[23.,14.,-18.],[4.,-18.,-90.]])]
    models=[RP([(0,m)],ks=1.3,kt=.7,rel=.09,J=.25,D=np.diag([.8,.3,-1.1])) for m in A]
    pi=np.ones(3)/3; Qrev=np.ones((3,3))*.8-np.eye(3)*2.4
    Qcyc=np.array([[-1.9,.1,1.8],[1.8,-1.9,.1],[.1,1.8,-1.9]])
    rows=[]; mr=0.; ml=0.
    for t in np.linspace(0,np.pi,181):
        B=50*np.array([np.sin(t)*np.cos(.63),np.sin(t)*np.sin(.63),np.cos(t)])
        arr=[]
        for mat,vec in [(Qrev,B),(Qrev,-B),(Qcyc,B),(Qcyc,-B),(Qcyc.T,-B)]:
            val,res,led=markov_yield(vec,mat,models,pi); arr.append(val);mr=max(mr,res);ml=max(ml,led)
        rows.append([float(np.degrees(t)),*arr])
    R=np.array(rows); rev=float(np.max(abs(R[:,1]-R[:,2]))); dual=float(np.max(abs(R[:,3]-R[:,5]))); cyc=float(np.max(abs(R[:,3]-R[:,4])))
    assert rev<1e-11 and dual<1e-11 and cyc>1e-8
    rng=np.random.default_rng(20261125); nn=rng.normal(size=(512,3));nn/=np.linalg.norm(nn,axis=1)[:,None]
    decerr=0.
    for n in nn:
        probs=c[0]+a*((U@n)**2-1/3); X,nh=decode(probs,a,Q);decerr=max(decerr,np.linalg.norm(X-np.outer(n,n),'fro'))
    assert decerr<1e-12
    # N per channel, independent events within each channel; no independence across channels needed for union bound.
    alpha=.05; theta=np.deg2rad(5); C=np.sqrt(7.5); budget=[]
    for amp in [abs(a),.01,.001,.0001,.00001]:
        for gain in [1.,.5,.1]:
            aa=amp*gain; eps=aa*np.sin(theta)/(C*(1+np.sin(theta))); N=math.ceil(math.log(12/alpha)/(2*eps**2)); budget.append([amp,gain,aa,eps,N,6*N])
    with (P/'r2_dynamic.csv').open('w') as f:
        q=csv.writer(f);q.writerow(['angle_deg','reversible_plus','reversible_minus','cyclic_plus','cyclic_minus','reverse_cyclic_minus']);q.writerows(rows)
    with (P/'r2_decoder_budget.csv').open('w') as f:
        q=csv.writer(f);q.writerow(['molecular_quadrupole_amplitude','binary_channel_gain','effective_amplitude','sample_mean_tolerance','N_per_channel','N_total']);q.writerows(budget)
    # Finite sample Monte Carlo (illustrative, not certificate); worst-case theorem uses union bound.
    mc=[]; N=int(budget[0][4]); n=nn[0]; probs=c[0]+a*((U@n)**2-1/3)
    for m in [1000,10000,100000,N]:
        Y=rng.binomial(m,probs,size=(2000,6))/m; ang=[]
        for yy in Y:
            _,nh=decode(yy,a,Q);ang.append(np.degrees(np.arccos(np.clip(abs(nh@n),0,1))))
        mc.append([m,float(np.median(ang)),float(np.quantile(ang,.95)),float(np.mean(np.array(ang)>5))])
    with (P/'r2_decoder_mc.csv').open('w') as f:
        q=csv.writer(f);q.writerow(['N_per_channel','median_deg','p95_deg','fraction_gt5deg']);q.writerows(mc)
    fig,ax=plt.subplots(figsize=(6.6,3.1)); tt=np.linspace(0,np.pi,361);ax.plot(np.degrees(tt),p(np.cos(tt)),label='Single aligned axis');ax.plot(np.degrees(tt),c[0]+S*c[2]*eval_legendre(2,np.cos(tt)),label='Exact ordered ensemble');ax.axhline(c[0],ls=':',label='Isotropic ensemble');ax.set(xlabel='Field angle (degree)',ylabel='Singlet yield');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(P/'r2_orientation.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.6,3.1));ax.plot(R[:,0],R[:,3]-R[:,4],label='Directed cycle: +B minus -B');ax.plot(R[:,0],R[:,1]-R[:,2],label='Reversible environment');ax.plot(R[:,0],R[:,3]-R[:,5],ls='--',label='Cycle with reversed path law');ax.set(xlabel='Field angle (degree)',ylabel='Yield difference');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(P/'r2_reversal.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.6,3.1)); bb=np.array(budget); 
    for gain in [1.,.5,.1]:
        b=bb[bb[:,1]==gain];ax.loglog(b[:,0],b[:,5],marker='o',label=f'Channel gain {gain:g}')
    ax.set(xlabel='Quadrupole amplitude (absolute probability)',ylabel='Sufficient total events');ax.grid(True,which='both',alpha=.22);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(P/'r2_budget.pdf');plt.close(fig)
    stats={'c2_exact_enclosure_decimal':[float(lo),float(hi)],'c2_exact_enclosure_rational':[str(lo),str(hi)],'legendre_coefficients':c,'a_S_0p4':a,'analytic_spectral_max_error':exacterr,'orientation_convolution_max_error':quaderr,'icosahedral_gram_error':frameerr,'exact_decoder_frobenius_max_error':decerr,'reversible_max_difference':rev,'reverse_cycle_max_difference':dual,'directed_cycle_max_difference':cyc,'dynamic_max_residual':mr,'dynamic_max_ledger_error':ml,'dynamic_rows':len(rows),'dynamic_solves':5*len(rows),'decoder_budget':budget,'monte_carlo':mc,'tail_at_7us_k_1_per_us':math.exp(-7),'published_tail_percent_correct':100*math.exp(-7)}
    (P/'r2_results.json').write_text(json.dumps(stats,indent=2)+'\n'); print(json.dumps(stats,indent=2))
if __name__=='__main__':main()
