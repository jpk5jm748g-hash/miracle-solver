"""V8 analytic theorem examples. All numerical specimens are synthetic.
No solver, internet access, material simulation or instrument experiment is used.
"""
from pathlib import Path
from fractions import Fraction as F
import json, math, platform
import numpy as np
from scipy.stats import chi2
import scipy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'; FIG=ROOT/'figures'
rng=np.random.default_rng(20261202)
op=lambda a:float(np.linalg.norm(a,2))
frob=lambda a:float(np.linalg.norm(a,'fro'))

def circ(v):
    # row at index r is row 0 shifted right by r.
    return np.array([np.roll(v,i) for i in range(len(v))])

def proj_circ_unitary(A):
    eig=np.fft.fft(A[:,0]); eig=np.where(np.abs(eig)>1e-15,eig/np.maximum(abs(eig),1e-15),1)
    col=np.fft.ifft(eig)
    return np.column_stack([np.roll(col,i) for i in range(len(col))])

def inverse_demo():
    d=5; L=6; K=(d-1)//2; k=np.arange(-K,K+1); M=2*K*(L-1)+1
    u=2*np.pi*np.arange(M)/M; omega=.37*k*k
    # Deliberately strong screen phases, while nonzero mean transmission remains.
    phases=rng.uniform(-1.8,1.8,(L,d)); phases[0,0]=-2.4; phases[-1,1]=2.4
    D=[proj_circ_unitary(circ(np.fft.fft(np.exp(1j*t))/d)) for t in phases]
    P=np.array([np.diag(np.exp(-1j*(omega+x*k))) for x in u])
    U=np.broadcast_to(D[0],(M,d,d)).copy()
    for A in D[1:]: U=A@P@U
    def reconstruct(Y,eps):
        Y=Y.copy(); rec=[]; bds=[]; e=eps
        for j in range(L-1):
            nu=K*(L-j-1); Z=np.mean(Y*np.exp(1j*nu*u)[:,None,None],axis=0)
            _,s,Vh=np.linalg.svd(Z)
            # Vh[0] is the desired row up to a scalar phase.
            A=proj_circ_unitary(circ(np.roll(Vh[0],-int(np.argmax(k)))))
            c=float(np.prod([abs(D[t][0,0]) for t in range(j+1,L-1)]))
            if e<c: b=2*math.sqrt(2*d)*e/(c-e)
            else: b=2*math.sqrt(d)
            b=min(b,2*math.sqrt(d)); bds.append(b)
            rec.append(A); Y=Y@A.conj().T@P.conj().transpose(0,2,1)
            e=e+b
        rec.append(Y.mean(axis=0)); bds.append(e)
        # All accumulated global phase conventions may vary, so align independently.
        errors=[]
        for A,B in zip(rec,D):
            w=np.vdot(B,A); errors.append(frob(A-B*(w/abs(w))))
        # The uniform suffix error is measured in Frobenius norm; true unitary factors
        # preserve it. The last mean therefore also has Frobenius error <= e.
        assert all(a<=b+1e-11 for a,b in zip(errors,bds)),(errors,bds)
        return errors,bds
    er0,bd0=reconstruct(U,0)
    E=rng.normal(size=U.shape)+1j*rng.normal(size=U.shape)
    eps=1e-9; E*=eps/max(frob(x) for x in E)
    er,bd=reconstruct(U+E,eps)
    assert max(er0)<1e-10
    np.savez_compressed(DATA/'v8_equal_gap.npz',tilts=u,modes=k,phases=phases,screens=D,exits=U,noise=E)
    fig,ax=plt.subplots(figsize=(7.0,3.0)); x=np.arange(1,L+1)
    ax.semilogy(x,np.maximum(er0,1e-17),'o-',label='Noiseless error')
    ax.semilogy(x,er,'s-',label='Perturbed error')
    ax.semilogy(x,bd,'^--',label='Deterministic bound')
    ax.set(xlabel='Recovered screen',ylabel='Aligned Frobenius error',xticks=x)
    ax.grid(alpha=.22);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(FIG/'v8_equal_gap.pdf');plt.close(fig)
    return dict(modes=d,layers=L,path_count=d**(L-1),frequency_count=M,phase_max=float(np.max(abs(phases))),interior_diagonal_magnitudes=[float(abs(A[0,0])) for A in D[1:-1]],noiseless_errors=er0,noise_frobenius=eps,noisy_errors=er,analytic_bounds=bd)

def damage_demo():
    # Four classical states: (energy label, secondary monitor label), each 0 or 1.
    D=[F(0),F(0),F(0),F(1)]; m1=[F(0),F(0),F(1),F(1)];m2=[F(0),F(1),F(0),F(1)]
    fit1=[x/2 for x in m1]; fit2=[-F(1,4)+(x+y)/2 for x,y in zip(m1,m2)]
    def val(r,a): return sum(x*y for x,y in zip(r,a))
    r1=[F(0),F(0),F(0),F(1)];s1=[F(0),F(0),F(1),F(0)]
    r2=[F(1,2),F(0),F(0),F(1,2)];s2=[F(0),F(1,2),F(1,2),F(0)]
    for fit,r,s,ms,ans in [(fit1,r1,s1,[m1],F(1,2)),(fit2,r2,s2,[m1,m2],F(1,4))]:
        assert max(abs(x-y) for x,y in zip(D,fit))==ans
        assert all(val(r,m)==val(s,m) for m in ms)
        assert abs(val(r,D)-val(s,D))==2*ans
    return dict(one_monitor_error='1/2',two_marginal_monitor_error='1/4',joint_monitor_error='0',exact_fraction_certified=True)

def qfi(r,dr):
    w,U=np.linalg.eigh(r); a=U.conj().T@dr@U
    return float(np.sum(2*abs(a)**2/(w[:,None]+w[None,:])))

def robust_demo():
    # Three-level path + erased flag, nominal versus small calibrated perturbation.
    # V maps input |0>,|1>,|lost> into output x environment (two labels).
    def iso(eta,bias):
        V=np.zeros((9,3),complex); W=V.copy()
        V[0,0]=1;V[3,1]=np.sqrt(eta)*np.exp(1j*bias);V[7,1]=np.sqrt(1-eta);V[8,2]=1
        W[3,1]=1j*V[3,1]
        return V,W
    def maps(V,W,r,dr):
        def pt(a): return np.trace(a.reshape(3,3,3,3),axis1=1,axis2=3)
        return pt(V@r@V.conj().T),pt(V@dr@V.conj().T+W@r@V.conj().T+V@r@W.conj().T)
    eta=.95; eta1=.950001; bias=1e-6; N=4; a=.05; d=3
    V,W=iso(eta,0);V1,W1=iso(eta1,bias)
    assert op(V.conj().T@V-np.eye(3))<1e-12 and op(V1.conj().T@V1-np.eye(3))<1e-12
    e=2*op(V-V1); B=2*max(op(W),op(W1)); delta=2*op(W-W1)+2*max(op(W),op(W1))*op(V-V1)
    R=np.array([[.5,.5,0],[.5,.5,0],[0,0,0]],complex);G=np.zeros((3,3),complex)
    r0,r1=R.copy(),R.copy();dr0,dr1=G.copy(),G.copy()
    for j in range(N):
        r0,dr0=maps(V,W,r0,dr0);r1,dr1=maps(V1,W1,r1,dr1)
    r0=(1-a)*r0+a*np.eye(d)/d;r1=(1-a)*r1+a*np.eye(d)/d;dr0*=1-a;dr1*=1-a
    t=(1-a)*(N*delta+N*(N-1)*B*e); E=(1-a)*N*e
    L=(1-a)*N*B*d/a; bound=2*L*t+L*L*E
    F0=qfi(r0,dr0);F1=qfi(r1,dr1)
    tn=lambda x: float(np.linalg.svd(x,compute_uv=False).sum())
    assert tn(r0-r1)<=E+1e-13 and tn(dr0-dr1)<=t+1e-13 and abs(F0-F1)<=bound+1e-13
    # On the same state a tighter local certificate is obtained from actual SLDs.
    def sld(r,dr):
        w,U=np.linalg.eigh(r);return U@(2*(U.conj().T@dr@U)/(w[:,None]+w[None,:]))@U.conj().T
    ell=max(op(sld(r0,dr0)),op(sld(r1,dr1)))
    local=2*ell*t+ell**2*E
    assert abs(F0-F1)<=local
    return dict(uses=N,nominal_eta=eta,perturbed_eta=eta1,phase_bias=bias,readout_depolarization=a,epsilon_diamond_upper=e,derivative_diamond_upper=delta,B=B,state_trace_bound=E,derivative_trace_bound=t,nominal_qfi=F0,perturbed_qfi=F1,observed_qfi_difference=abs(F0-F1),uniform_qfi_difference_bound=bound,local_sld_norm=ell,local_qfi_difference_bound=local,synthetic=True)

def qr_factors(U):
    R=U.copy(); gates=[];d=len(U)
    for j in range(d-1):
        for i in range(d-1,j,-1):
            a,b=R[i-1,j],R[i,j];r=np.hypot(abs(a),abs(b))
            if r<1e-15:continue
            G=np.array([[a.conjugate(),b.conjugate()],[-b,a]])/r
            R[[i-1,i],:]=G@R[[i-1,i],:];gates.append((i-1,i,G))
    phases=np.diag(np.diag(R)); out=phases.copy()
    for i,j,G in reversed(gates):out[[i,j],:]=G.conj().T@out[[i,j],:]
    assert op(out-U)<1e-12
    return out,len(gates)

def relay_demo():
    d=9
    def unit():
        q,r=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)));return q@np.diag(np.diag(r)/abs(np.diag(r)))
    A=unit()@np.diag(np.linspace(.9995,1,d))@unit();U,s,Vh=np.linalg.svd(A);smin=min(s)
    V,n1=qr_factors(Vh.conj().T);Uh,n2=qr_factors(U.conj().T)
    K=V@np.diag(smin/s)@Uh
    residual=op(K@A-smin*np.eye(d));assert residual<1e-12 and op(K)<=1+1e-12
    banks=n1+n2+3; budget=1e-5; per=budget/banks
    # Three diagonal banks: two phase banks and the attenuation bank.
    fig,ax=plt.subplots(figsize=(7.3,3.0));ax.axis('off');ax.set_xlim(0,10);ax.set_ylim(0,4)
    labels=[('Calibrated\nrelay $A$',.25),('$U^\\dagger$\n36 mode mixers',2.65),('Diagonal loss\n$s/\\sigma_i$',5.05),('$V$\n36 mode mixers',7.45)]
    for lab,x in labels:
        p=FancyBboxPatch((x,1.65),2.1,1.15,boxstyle='round,pad=.08',fc='#e6eff5',ec='#284b63');ax.add_patch(p);ax.text(x+1.05,2.225,lab,ha='center',va='center',fontsize=10)
    for x in [2.4,4.8,7.2]:ax.annotate('',xy=(x+.22,2.225),xytext=(x-.04,2.225),arrowprops={'arrowstyle':'->','color':'#284b63'})
    ax.text(5,3.35,'Nine-mode passive inverse: 72 two-mode gates + 3 diagonal banks',ha='center',fontsize=11,weight='bold')
    ax.text(5,.8,'Uniform successful amplitude $s$; failure ports are monitored.\nAbstract mode-network specification, not a fabricated electron-optical layout.',ha='center',fontsize=9)
    fig.tight_layout();fig.savefig(FIG/'v8_mode_network.pdf');plt.close(fig)
    return dict(modes=d,mixers=n1+n2,diagonal_banks=3,minimum_singular_value=float(smin),corrected_identity_residual=residual,corrector_norm=op(K),per_block_error_budget=per,passes=35,ideal_throughput=float(smin**70),synthetic=True)

def dose_demo():
    # First-event exponential exposure model; synthetic, not Susi raw data.
    k=60; rate=2e-8; X=rng.exponential(1/rate,k);E=float(X.sum());alpha=.05
    lo=float(chi2.ppf(alpha/2,2*k)/(2*E));hi=float(chi2.ppf(1-alpha/2,2*k)/(2*E))
    n=10000; totals=rng.gamma(k,1/rate,n);p=2*rate*totals
    coverage=float(np.mean((p>=chi2.ppf(alpha/2,2*k))&(p<=chi2.ppf(1-alpha/2,2*k))))
    assert abs(coverage-.95)<.015
    np.savetxt(DATA/'v8_synthetic_first_event_exposures.csv',X,delimiter=',',header='synthetic_exposure_electrons_per_A2',comments='')
    return dict(events=k,true_synthetic_rate_A2=rate,total_exposure_per_A2=E,mle_rate_A2=k/E,ci95=[lo,hi],coverage_repetitions=n,coverage=coverage,zero_event_upper_for_1e9_exposure=-math.log(.05)/1e9,synthetic=True)

def reference_demo():
    # Deterministic quadrature reconstruction, with no empirical shot claim.
    a=.47*np.exp(.74j); r=.82*np.exp(-.41j)
    p=abs(a+np.exp(1j*np.arange(4)*np.pi/2)*r)**2/4
    rec=((p[0]-p[2])+1j*(p[1]-p[3]))/r.conjugate()
    assert abs(rec-a)<1e-14
    M,d,e,alpha=21,5,1e-3,.05
    n=math.ceil(4*d*d*math.log(8*M*d*d/alpha)/e**2)
    return dict(quadrature_residual=float(abs(rec-a)),shots_per_setting_sufficient=n,settings=4*M*d*d,total_shots_sufficient=4*M*d*d*n,target_exit_error=e,confidence=1-alpha,ideal_reference_magnitude=1,not_executed_shots=True)

if __name__=='__main__':
    out=dict(inverse=inverse_demo(),damage=damage_demo(),robust=robust_demo(),relay=relay_demo(),dose=dose_demo(),reference=reference_demo(),environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__,seed=20261202))
    (DATA/'verification_v8.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
