"""Curved rectangular-torus reference, finite Galerkin and exact analytic gates.
Not a silica-air resonator, no experimental or ab initio claims.
Run OPENBLAS_NUM_THREADS=1 python code/advance_r03.py.
"""
import json, math, pathlib, platform, sys
import numpy as np
import scipy
from scipy.linalg import eigh, eigvals, solve_continuous_lyapunov
from numpy.polynomial.legendre import leggauss, legvander, Legendre
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=pathlib.Path(__file__).resolve().parents[1]
c=299792458.; h=6.62607015e-34; hb=h/(2*math.pi); kb=1.380649e-23
# 2016 Smith et al. Table 1 (rounded); enforce exact isotropy C11=C12+2C44 and eta11=eta12+2eta44.
rho=2200.; n=1.45; lam=16.1; mu=31.2; vl=math.sqrt((lam+2*mu)*1e9/rho)
vlambda=1.29e-3; vmu=.16e-3; p11=.12; p12=.27
# All cross-section coordinates in micrometres. Separate reference from R02 disk.
R=2981.1516998509003; W=3.; H=2.; mp=-17454; ms=17455; q=ms-mp
lo,hi=R-W/2,R+W/2; efac=c*1e6/(2*math.pi*n); afac=math.sqrt(1e9/rho)*1e6/(2*math.pi)
volume_factor=2*math.pi*R*1e-18 # convert weighted cross-section in um^2 to volume (m^3)
tau=min(vmu/(mu*1e9),(vlambda+2*vmu/3)/((lam+2*mu/3)*1e9))

def optical(m, N):
    z,w=leggauss(max(2*N+12,96)); x=z*W/2; wt=w*W/2; r=R+x
    j=np.arange(1,N+1); S=np.sqrt(2/W)*np.sin(np.pi*(x[:,None]+W/2)*j/W)
    K=np.diag((np.pi*j/W)**2)+S.T@((wt*(m*m-.25)/r**2)[:,None]*S)
    ev,U=eigh(K,subset_by_index=[0,0]); u=U[:,0]; u*=np.sign(u[0]); v=ev[0]
    def val(x):
        x=np.asarray(x); s=np.sqrt(2/W)*np.sin(np.pi*(x[:,None]+W/2)*j/W); ds=np.sqrt(2/W)*(np.pi*j/W)*np.cos(np.pi*(x[:,None]+W/2)*j/W)
        F=(s@u)*np.sqrt(R/(R+x)); dF=(ds@u)*np.sqrt(R/(R+x))-F/(2*(R+x))
        return F,dF
    return float(v),val,float(np.linalg.norm(K@u-v*u)/np.linalg.norm(K@u))
# Exact lower/upper bounds from the potential and fundamental Dirichlet Poincare inequality.
def obounds(m):
    return ((math.pi/W)**2+(m*m-.25)/hi**2,(math.pi/W)**2+(m*m-.25)/lo**2)
opt=[]
for N in (12,24,48,72):
    vp,fp,rp=optical(mp,N); vs,fs,rs=optical(ms,N)
    opt.append(dict(N=N,pump_Hz=efac*math.sqrt(vp),signal_Hz=efac*math.sqrt(vs),beat_Hz=efac*(math.sqrt(vs)-math.sqrt(vp)),algebraic_residual=max(rp,rs)))
vp,fp,_=optical(mp,72); vs,fs,_=optical(ms,72); op=efac*math.sqrt(vp); os=efac*math.sqrt(vs); beat=os-op
bp,bs=obounds(mp),obounds(ms); diff=ms*ms-mp*mp
split_bounds=[efac*diff/hi**2/(math.sqrt(bp[1])+math.sqrt(bs[1])),efac*diff/lo**2/(math.sqrt(bp[0])+math.sqrt(bs[0]))]
assert split_bounds[0]<=beat<=split_bounds[1]

def basis(p,x,a):
    xx=x/a; B=legvander(xx,p); D=np.column_stack([Legendre.basis(j).deriv()(xx)/a for j in range(p+1)]); fac=np.sqrt((2*np.arange(p+1)+1)/(2*a)); return B*fac,D*fac

def assembly(p,nquad):
    g,w=leggauss(nquad); x=g*W/2; z=g*H/2; X,Z=np.meshgrid(x,z,indexing='ij'); xx=X.ravel(); zz=Z.ravel(); r=R+xx
    wt=(w[:,None]*w[None,:]*W*H/4).ravel()*r/R
    U,DU=basis(p,x,W/2); V,DV=basis(p,z,H/2)
    def kron(A,B):return np.einsum('ia,jb->ijab',A,B).reshape(nquad*nquad,(p+1)**2)
    F=kron(U,V); dx=kron(DU,V); dz=kron(U,DV); ns=F.shape[1]; zero=np.zeros_like(F); inv=1/r[:,None]; az=1j*q*inv*F
    def cat(a,b,c):return np.concatenate([a,b,c],axis=1)
    # engineering shear strains represented as sqrt(2)*tensor shear; complex cylindrical components.
    rr=cat(dx,zero,zero); pp=cat(inv*F,az,zero); zzs=cat(zero,zero,dz)
    rp=cat(az,dx-inv*F,zero)/math.sqrt(2); rz=cat(dz,zero,dx)/math.sqrt(2); pz=cat(zero,dz,az)/math.sqrt(2)
    tr=rr+pp+zzs
    def gram(S): return S.conj().T@(wt[:,None]*S)
    Gtr=gram(tr); Gdev=sum(gram(S) for S in (rr,pp,zzs,rp,rz,pz))
    K=lam*Gtr+2*mu*Gdev; Kv=vlambda*Gtr+2*vmu*Gdev
    M0=F.T@(wt[:,None]*F); M=scipy.linalg.block_diag(M0,M0,M0)
    K=(K+K.conj().T)/2; Kv=(Kv+Kv.conj().T)/2
    # Fields normalized by cross-section; z-independent Ez. PE strain drive.
    Fp,_=fp(xx); Fs,_=fs(xx); prod=Fs*Fp/H
    strain=p12*tr+(p11-p12)*zzs
    drive=(wt*prod)@strain # linear functional on complex displacement
    return dict(K=K,Kv=Kv,M=M,F=F,wt=wt,drive=drive,tr=tr,rr=rr,pp=pp,zzs=zzs,xx=xx,zz=zz,r=r,prod=prod)

def calc(p):
    a=assembly(p,p+9); K,Kv,M=a['K'],a['Kv'],a['M']; vals,U=eigh(K,M,driver='gvd'); assert min(vals)>0
    f=afac*np.sqrt(vals); massres=np.max(abs(U.conj().T@M@U-np.eye(len(vals))))
    er=np.linalg.norm(K@U-(M@U)*vals,axis=0)/np.maximum(np.linalg.norm(K@U,axis=0),1e-300)
    # dimensional normalization: mass = rho * volume_factor; displacement coefficients normalized by M.
    zpf=np.sqrt(hb/(2*(2*math.pi*f)*rho*volume_factor)); l=a['drive']@U
    g_signed=math.pi*math.sqrt(op*os)*n*n*1e6*zpf*l # 2pi g0_Hz? pref = sqrt(omega_s omega_p)/2
    g0=abs(g_signed)/(2*math.pi)
    gamma=1e12/rho*np.real(np.einsum('ij,ij->j',U.conj(),Kv@U))/(2*math.pi)
    lower=tau*(2*math.pi*f)**2/(2*math.pi)
    assert np.min(gamma/lower)>1-1e-10
    # Viscous modal damping is first-order projection, not damped QEP eigenvalues.
    near=np.flatnonzero(abs(f-beat)<.5e9); idx=int(near[np.argmax(g0[near])]) if len(near) else int(np.argmin(abs(f-beat)))
    closest=int(np.argmin(abs(f-beat)))
    # Compliance bound in physical units, using isotropic compliance C^-1 on p:T for E along z.
    # F = n^2 * optical product/volume_factor * diag(p12,p12,p11); integrate physical volume.
    trace=2*p12+p11; mean=trace/3; dev2=2*(p12-mean)**2+(p11-mean)**2; bulk=(lam+2*mu/3)*1e9
    comp=n**4/volume_factor*np.sum(a['wt']*a['prod']**2)*(dev2/(2*mu*1e9)+trace**2/(9*bulk))
    # Check Bessel bound: sum angular g^2 / angular Omega <= hbar omega_s omega_p/8 * compliance
    bessel=hb*(2*math.pi*op)*(2*math.pi*os)/8*comp
    partial=float(np.sum((2*math.pi*g0)**2/(2*math.pi*f)))
    assert partial <= bessel*(1+1e-9)
    def row(j):
        # wall radiation-pressure cross matrix element on PEC. f_s and f_p have angular signs.
        # integral normalized by optical electric norm, dimensions um^-1 before SI conversion.
        uv=U[:,j]; ns=(p+1)**2; g,w=leggauss(p+16); zb=g*H/2; wz=w*H/2; xb=g*W/2; wx=w*W/2
        def displacement(x,z,component):
            B,_=basis(x=x,p=p,a=W/2); C,_=basis(x=z,p=p,a=H/2); return np.einsum('ij,ij->i',np.einsum('ia,ab->ib',B,uv[component*ns:(component+1)*ns].reshape(p+1,p+1)),C)
        surf=0j
        # radial walls: Ez=0, magnetic cross product due to radial derivative.
        for sign in (-1,1):
            xs=np.full_like(zb,sign*W/2); rr=R+sign*W/2; _,dp=fp(xs); _,ds=fs(xs)
            stress=dp*ds/(H*math.sqrt(vp*vs))
            surf+=np.sum(wz*(rr/R)*sign*displacement(xs,zb,0)*stress)
        # z caps: n.H=0, E_n nonzero; H_phi/H_r cross products from opposite angular momenta.
        FFp,dp=fp(xb); FFs,ds=fs(xb); rr=R+xb
        stress=(dp*ds+(mp*ms/rr**2)*FFp*FFs)/(H*math.sqrt(vp*vs))-FFp*FFs/H
        for sign in (-1,1):
            zs=np.full_like(xb,sign*H/2)
            surf+=np.sum(wx*(rr/R)*sign*displacement(xb,zs,2)*stress)
        # signed off-diagonal narrowband stress estimate, not dielectric interface operator.
        gb=-math.pi*math.sqrt(op*os)*1e6*zpf[j]*surf/(2*math.pi)
        return dict(index=j,acoustic_Hz=float(f[j]),detuning_Hz=float(f[j]-beat),g0_PE_Hz=float(g0[j]),g0_PEC_wall_stress_Hz=float(abs(gb)),g0_coherent_sum_Hz=float(abs(g_signed[j]/(2*math.pi)+gb)),viscous_modal_linewidth_Hz=float(gamma[j]),viscosity_lower_Hz=float(lower[j]),zpf_scale_m=float(zpf[j]),eigen_residual=float(er[j]))
    out=dict(p=p,dimension=len(vals),mass_orthogonality=float(massres),max_eigen_residual=float(er.max()),modes_in_half_GHz=len(near),strongest_near=row(idx),closest=row(closest),bessel_partial_per_s=partial,bessel_upper_per_s=float(bessel),min_viscosity_ratio=float(np.min(gamma/lower)))
    # sample strongest-near displacement on regular mesh for plot, not absolute phase.
    grid=np.linspace(-1,1,90); B,_=basis(p,grid*W/2,W/2); C,_=basis(p,grid*H/2,H/2); v=U[:,idx]; field=np.stack([B@v[k*(p+1)**2:(k+1)*(p+1)**2].reshape(p+1,p+1)@C.T for k in range(3)])
    return out, f,g0,field
rows=[]
for p in (6,8,10,12,14,16,18):
    out,f,g0,field=calc(p); rows.append(out); print('p=',p,'strongest=',out['strongest_near'],'closest=',out['closest']['detuning_Hz'],'bessel ratio',out['bessel_partial_per_s']/out['bessel_upper_per_s'],flush=True)
last=rows[-1]; pick=last['strongest_near']; fB=pick['acoustic_Hz']; gi=pick['viscous_modal_linewidth_Hz']; g0max=pick['g0_PE_Hz']; ki=1e6
# Model-only optimistic resonant requirements ignoring detuning, PEC wall and all additional loss.
req=[]
for eta in (.9,.99,.999):
    C=4*eta/(1-eta)**2; G=math.sqrt(C*ki*gi/4); N=(G/g0max)**2
    req.append(dict(target=eta,required_G_Hz=G,pump_photons=N,pump_stored_J=h*op*N,pump_heat_W_per_abs_linewidth_Hz=2*math.pi*h*op*N,loaded_acoustic_Hz=gi*2/(1-eta)))
# Independent finite passive network simulations for integrated/pointwise theorem (no external solver needed).
rng=np.random.default_rng(20261201); max_ratio=0.; max_ledger=0.; max_unit=0.; max_sat=0.
for _ in range(100):
    na,nb=3,4; ni=na+nb; la=np.exp(rng.uniform(-3,2,na)); lb=np.exp(rng.uniform(-3,2,nb)); ga=np.diag(la); gb=np.diag(lb)
    K=rng.normal(size=(na,nb))+1j*rng.normal(size=(na,nb)); K*=.5; F=rng.normal(size=(na,na))+1j*rng.normal(size=(na,na)); J=rng.normal(size=(nb,nb))+1j*rng.normal(size=(nb,nb)); Ha=(F+F.conj().T)/2; Hb=(J+J.conj().T)/2
    Hmat=np.block([[Ha,K],[K.conj().T,Hb]]); L=np.diag(np.sqrt(np.r_[la,lb])); E=np.diag(np.exp(rng.uniform(-2,2,ni))); B=np.column_stack([E,L]); A=-1j*Hmat-B@B.conj().T/2
    C=4*np.linalg.norm(K/np.sqrt(la[:,None]*lb[None,:]),2)**2; eta=(math.sqrt(1+C)-1)/(math.sqrt(1+C)+1)
    for w in (-2.,0.,2.):
        S=np.eye(2*ni)-B.conj().T@np.linalg.solve(-1j*w*np.eye(ni)-A,B); T=S[na:ni,:na]; e=np.linalg.norm(T,2)**2; max_ratio=max(max_ratio,e/eta); max_unit=max(max_unit,np.max(abs(S.conj().T@S-np.eye(2*ni))))
    # arbitrary finite energy optical initial state: output integral via Lyapunov with optical initial storage denominator.
    init=np.r_[rng.normal(size=na)+1j*rng.normal(size=na),np.zeros(nb)]; outmatrix=np.zeros((ni,ni)); outmatrix[na:,na:]=E[na:,na:]@E[na:,na:]
    Q=solve_continuous_lyapunov(A.conj().T,-outmatrix); e=(init.conj()@Q@init).real/(init.conj()@init).real; max_ratio=max(max_ratio,e/eta)
    PP=solve_continuous_lyapunov(A.conj().T,-B@B.conj().T); max_ledger=max(max_ledger,np.max(abs(PP-np.eye(ni))))
    # Achievability for aligned singular channel embedded in a network; detunings zero.
    x=math.sqrt(1+C); ka=1.; gb0=1.; k=math.sqrt(C)/2; M0=np.array([[(1+x)/2,1j*k],[1j*k,(1+x)/2]]); et=abs(x*np.linalg.inv(M0)[1,0])**2; max_sat=max(max_sat,abs(et-eta))
assert max_ratio<=1+1e-10 and max_unit<1e-11 and max_ledger<1e-10 and max_sat<1e-12
# Quantum channel damping and pairing stability in an illustrative finite Nambu drift.
# A=-D-iH0 plus pairing block; check exact sufficient dissipative norm gate.
worst=-np.inf; minmargin=np.inf
for _ in range(100):
    nmode=5; D=np.diag(rng.uniform(1.,2.,nmode)); X=rng.normal(size=(nmode,nmode))+1j*rng.normal(size=(nmode,nmode)); H0=(X+X.conj().T)/2; Y=rng.normal(size=(nmode,nmode))+1j*rng.normal(size=(nmode,nmode)); Y=(Y+Y.T)/2; Y*=.8/np.linalg.norm(Y,2)
    A=np.block([[-D-1j*H0,-1j*Y],[1j*Y.conj(),-D+1j*H0.conj()]])
    margin=np.min(np.diag(D))-.8; maxreal=np.max(eigvals(A).real); worst=max(worst,maxreal); minmargin=min(minmargin,margin); assert maxreal <= -margin+1e-11
out=dict(scope='Curved rectangular torus: exact TM_z Maxwell family with ideal PEC, traction-free isotropic 3D elastic Galerkin, bulk photoelastic and narrowband PEC stress overlaps. No dielectric-air radiation, real output coupler, or ab initio/cryogenic certification.',environment=dict(python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__),material=dict(n=n,rho_kg_m3=rho,lambda_GPa=lam,mu_GPa=mu,p11=p11,p12=p12,eta_lambda_Pas=vlambda,eta_mu_Pas=vmu,tau_min_s=tau,longitudinal_speed_m_s=vl,viscous_lower_11GHz_Hz=tau*2*math.pi*(11e9)**2),geometry=dict(R_um=R,width_um=W,height_um=H,pump_m=mp,signal_m=ms,phonon_q=q,volume_m3=volume_factor*W*H),optical_convergence=opt,analytic_beat_bounds_Hz=split_bounds,elastic_convergence=rows,optimistic_resonant_requirements=req,network_tests=dict(networks=100,frequencies_each=3,max_observed_efficiency_over_bound=max_ratio,max_unitarity_error=max_unit,max_integrated_ledger_error=max_ledger,max_aligned_equality_error=max_sat),nambu_tests=dict(samples=100,worst_max_real_eigenvalue=worst,minimum_guaranteed_margin=minmargin))
(P/'data'/'r03_results.json').write_text(json.dumps(out,indent=2))
# Plot converged sample, rather than imply real device certification.
plt.figure(figsize=(7,3.6)); mask=abs(f-beat)<1.6e9; plt.scatter(f[mask]/1e9,g0[mask],s=15,label='Ritz modes, p=18'); plt.axvline(beat/1e9,color='black',linestyle='--',label='Optical beat'); plt.xlabel('Acoustic frequency (GHz)'); plt.ylabel('Photoelastic $|g_0|/2\\pi$ (Hz)'); plt.legend(); plt.grid(alpha=.25); plt.tight_layout(); plt.savefig(P/'figures'/'r03_spectrum.pdf'); plt.close()
plt.figure(figsize=(5.7,3.5)); mag=np.sqrt(np.sum(abs(field)**2,axis=0)); plt.imshow(mag.T/mag.max(),origin='lower',extent=(-W/2,W/2,-H/2,H/2),aspect='equal',cmap='viridis'); plt.xlabel('Radial offset (µm)'); plt.ylabel('Axial coordinate (µm)'); plt.colorbar(label='Normalized displacement magnitude'); plt.tight_layout(); plt.savefig(P/'figures'/'r03_mode.pdf'); plt.close()
print(json.dumps(out,indent=2))
