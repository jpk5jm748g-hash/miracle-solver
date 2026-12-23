"""R03: deterministic local checks. No specialist solver in this script.
Float evaluations of proved error inequalities, not outward-rounded certificates.
"""
from pathlib import Path
import json, platform, sys
import numpy as np
from scipy.linalg import solve_continuous_lyapunov
import scipy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]; V=R/'verification'; F=R/'figures'
rng=np.random.default_rng(20261202)
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1.]); j=1j*sy
I2=np.eye(2)
def op(a):return float(np.linalg.norm(a,2))
def fn(a):return float(np.linalg.norm(a,'fro'))
def trace(a):return float(np.trace(a).real)
def dual(a,J):return J@a.T@J.conj().T

def budget():
    worst=0.; eq=0.; ident=0.; gram=0.; ratios=[]
    for n in range(1,7):
        for k in range(60):
            z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); h=(z+z.conj().T)/2
            l=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); r=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); L=l@l.conj().T; Rr=r@r.conj().T
            D=-1j*h-(L+Rr)/2
            X=solve_continuous_lyapunov(D,-L)
            a,b=trace(L),trace(Rr); t=trace(Rr@X); lim=a*b/(a+b); ratios.append(t/lim)
            worst=max(worst,t-lim); ident=max(ident,abs(t-trace(L@(np.eye(n)-X)@(np.eye(n)-X)+Rr@X@X)))
            gram=max(gram,-float(np.linalg.eigvalsh(X).min()),float(np.linalg.eigvalsh(X).max())-1)
        for a,b in [(1.,1.),(1.,3.),(.2,4.)]:
            # Spin-paired Kramers resonance with A,B the total resource traces.
            L=a/2*I2; Rr=b/2*I2; D=-(L+Rr)/2
            X=solve_continuous_lyapunov(D,-L); eq=max(eq,abs(trace(Rr@X)-a*b/(a+b)))
    assert max(worst,eq,ident,gram)<1e-9
    return dict(random_cases=360,saturation_cases=18,max_excess=worst,identity_residual=ident,gramian_violation=gram,saturation_error=eq,max_random_ratio=max(ratios))

def surface(e,b):
    if abs(e)<2*b: return (e-1j*np.sqrt(4*b*b-e*e))/(2*b*b)
    return 2/(e+np.copysign(np.sqrt(max(0,e*e-4*b*b)),e))

def geom():
    lines=(R/'data/chfclbr_nist.xyz').read_text().splitlines()[2:]; p=np.array([[float(x) for x in l.split()[1:]] for l in lines]); z=np.rint(1e4*p).astype('int64'); q=z[1:4]-z[4]; a,b,c=[[int(v) for v in x] for x in q]
    det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]); detf=det/1e12
    lens=np.linalg.norm(q/1e4,axis=1); eps=np.sqrt(3)*1e-4 # +/-0.00005 A per original coordinate; difference error <= 0.0001
    err=eps*(lens[0]*lens[1]+lens[0]*lens[2]+lens[1]*lens[2])+eps**2*lens.sum()+eps**3
    zz=[6,35,17,9,1]; nuc=sum(zz[i]*zz[k]/np.linalg.norm(p[i]-p[k])*.529177210903 for i in range(5) for k in range(i))
    assert abs(detf)>err
    return dict(determinant_integer=det,determinant_A3=detf,mirror_A3=-detf,rounding_only_bound_A3=float(err),nuclear_repulsion_hartree=float(nuc),electrons=sum(zz),bond_lengths_A=np.linalg.norm(p[1:]-p[0],axis=1).tolist())

def one(chi,lam=.19):
    r=np.array([[0.,0.,0.],[1.,.2,.5],[-.4,1.2,.8],[.7,.6,1.6]]); r[:,0]*=chi
    h=np.zeros((8,8),complex)
    for a in range(4): h[2*a:2*a+2,2*a:2*a+2]=.13*a*I2
    for a in range(4):
        for b in range(a+1,4):
            v=np.cross(r[a]-r.mean(axis=0),r[b]-r.mean(axis=0)); v/=np.linalg.norm(v)
            A=-.7*I2+1j*lam*(v[0]*sx+v[1]*sy+v[2]*sz)
            h[2*a:2*a+2,2*b:2*b+2]=A; h[2*b:2*b+2,2*a:2*a+2]=A.conj().T
    return h

def vib(E,N,chi=1,lam=.19,bc=.30):
    h=one(chi,lam); d=len(h); w=.55; b=1.5; v=.9; B=bc*np.diag(np.repeat([.2,1.,-.55,.35],2)); H=np.kron(np.eye(N+1),h)+np.kron(np.diag(w*np.arange(N+1)),np.eye(d)); shift=np.diag(np.sqrt(np.arange(1,N+1)),1); H+=np.kron(shift+shift.T,B)
    W0=np.zeros((d,4)); W0[:2,:2]=v*I2.real; W0[-2:,2:]=v*I2.real; G0=W0@W0.T; sig=np.zeros_like(H); Wcols=[]; labels=[]
    for k in range(N+1):
        sf=surface(E-w*k,b); sig[k*d:(k+1)*d,k*d:(k+1)*d]=sf*G0
        if abs(E-w*k)<2*b:
            col=np.zeros((d*(N+1),4)); col[k*d:(k+1)*d]=np.sqrt(-2*sf.imag)*W0; Wcols.append(col); labels.extend([(k,'L'),(k,'L'),(k,'R'),(k,'R')])
    W=np.concatenate(Wcols,axis=1); A=E*np.eye(len(H))-H-sig
    # all propagating channels and last oscillator block solved in one factorization
    tail=np.eye(len(H))[:,-d:]; ans=np.linalg.solve(A,np.concatenate([W,tail],axis=1)); x=ans[:,:W.shape[1]]; Y=ans[:,W.shape[1]:]
    S=np.eye(W.shape[1])-1j*W.T@x; J=np.kron(np.eye(len(S)//2),j)
    l0=np.array([i for i,z in enumerate(labels) if z==(0,'L')]); r0=np.array([i for i,z in enumerate(labels) if z==(0,'R')]); other=np.array([i for i,z in enumerate(labels) if z[0]!=0],int); rout=np.array([i for i,z in enumerate(labels) if z[1]=='R']); ri=np.array([i for i,z in enumerate(labels) if z[1]=='R' and z[0]!=0],int)
    t=S[np.ix_(rout,l0)]; q=t@t.conj().T; g=trace(q); s=trace(np.kron(np.eye(len(rout)//2),sz)@q); q0=S[np.ix_(r0,l0)]; s0=trace(sz@q0@q0.conj().T); li=fn(S[np.ix_(ri,l0)])**2; lr=fn(S[np.ix_(other,r0)])**2
    # Closed tail: H_tail + Re Sigma - E >= gap I, by Young's inequality.
    gap=w*(N+1)/2-op(h)-2*op(B)**2/w-op(G0)/b-E
    kap=(N+1)*op(B)**2/gap if gap>0 else np.inf
    qcon=kap*op(Y[-d:,:]); tx=fn(x[-d:,l0]); err=op(W)*op(Y)*kap*tx/(1-qcon) if qcon<1 and gap>0 else np.inf
    dg=2*np.sqrt(2)*err
    dp=2*dg/(g-dg) if g>dg else np.inf
    return dict(E=E,N=N,g=g,P=s/g,s=s,s_elastic=s0,forward_inelastic=li,reverse_inelastic=lr,sideband_bound=li+lr,tail_gap=gap,tail_contraction=qcon,t_error_bound=err,g_error_bound=dg,P_error_bound=dp,unitarity=op(S@S.conj().T-np.eye(len(S))),TR=op(S-dual(S,J)),open_channels=len(S),sidebands=[dict(n=int(k),g=fn(S[np.ix_(np.array([i for i,z in enumerate(labels) if z==(k,'R')]),l0)])**2) for k in sorted(set(z[0] for z in labels))])

def vibrations():
    rows=[]; maxmirror=0.; maxnull=0.; maxres=0.; maxbound=0.; maxerr=0.
    for E in np.linspace(-.4,1.2,33):
        a=vib(float(E),20); b=vib(float(E),20,-1); c=vib(float(E),20,1,0.); d=vib(float(E),20,1,.19,0.)
        rows.append(a); maxmirror=max(maxmirror,abs(a['g']-b['g']),abs(a['P']+b['P'])); maxnull=max(maxnull,abs(c['P']),abs(d['P'])); maxres=max(maxres,*[max(x['unitarity'],x['TR']) for x in [a,b,c,d]])
        maxbound=max(maxbound,abs(a['s'])-a['sideband_bound'],abs(a['s_elastic'])-a['reverse_inelastic']); maxerr=max(maxerr,a['P_error_bound']); assert np.isfinite(a['P_error_bound'])
    a=max(rows,key=lambda x:abs(x['P'])); conv=[vib(a['E'],n) for n in [12,16,20,24,28]]
    assert max(maxmirror,maxnull,maxres,maxbound)<1e-8
    # Analytic residual estimates do not depend on the larger-cutoff calculation.
    for x in conv[1:]: assert abs(x['P']-conv[-1]['P']) <= x['P_error_bound']+conv[-1]['P_error_bound']+1e-11
    fig,axs=plt.subplots(2,1,figsize=(7,5),sharex=True,layout='constrained')
    es=[x['E'] for x in rows]; axs[0].plot(es,[x['g']/2 for x in rows],label='transmission / 2'); axs[0].plot(es,[x['forward_inelastic']/2 for x in rows],label='inelastic / 2'); axs[0].legend(); axs[0].set_ylabel('Probability'); axs[1].plot(es,[x['P'] for x in rows],label='Pz'); axs[1].plot(es,[-x['P'] for x in rows],ls='--',label='mirrored Pz'); axs[1].set(xlabel='Total energy / hopping unit',ylabel='Spin polarization'); axs[1].legend();
    for ax in axs:ax.grid(alpha=.25)
    fig.savefig(F/'vibronic_r03.pdf');plt.close(fig)
    return dict(energies=33,finite_solves=137,mirror_residual=maxmirror,zero_SOC_or_phonon_P=maxnull,unitarity_or_TR_residual=maxres,sideband_bound_excess=maxbound,max_P_tail_bound=maxerr,peak=a,convergence=conv,samples=rows)

def collisions():
    # Hubbard dimer in complete 16-state Fock space, spin orbit on the link.
    h=one(1)[:4,:4]; dim=16
    C=[]
    for k in range(4):
        c=np.zeros((dim,dim),complex)
        for x in range(dim):
            if x&(1<<k): c[x^(1<<k),x]=(-1)**((x&((1<<k)-1)).bit_count())
        C.append(c)
    num=[c.conj().T@c for c in C]; N=sum(num); Sz=num[0]-num[1]+num[2]-num[3]; H=sum(h[a,b]*C[a].conj().T@C[b] for a in range(4) for b in range(4))+1.3*(num[0]@num[1]+num[2]@num[3]); beta=1.7; muL=.6; muR=-.4; al=.36; ar=.64
    def tau(mu):
        e,U=np.linalg.eigh(H-mu*N); p=np.exp(-beta*(e-e.min()));p/=p.sum();return (U*p)@U.conj().T
    l,r=tau(muL),tau(muR); den=al+ar-al*ar; before=((1-ar)*al*l+ar*r)/den; after=(1-al)*before+al*l; again=(1-ar)*after+ar*r
    q=trace(N@(after-before)); exact=al*ar/den*trace(N@(l-r)); sp=max(abs(trace(Sz@before)),abs(trace(Sz@after))); ent=beta*(muL-muR)*q
    # Test complete partial swap map on arbitrary noncommuting density matrices by direct unitary evolution for d=16.
    a=rng.normal(size=(dim,dim))+1j*rng.normal(size=(dim,dim)); rho=a@a.conj().T;rho/=trace(rho)
    sw=np.eye(dim**2).reshape(dim,dim,dim,dim).transpose(0,1,3,2).reshape(dim**2,dim**2); U=np.sqrt(1-al)*np.eye(dim**2)-1j*np.sqrt(al)*sw
    joint=U@np.kron(rho,l)@U.conj().T; reduced=np.trace(joint.reshape(dim,dim,dim,dim),axis1=1,axis2=3)
    formula=(1-al)*rho+al*l+1j*np.sqrt(al*(1-al))*(rho@l-l@rho)
    resid=op(reduced-formula)
    assert max(op(again-before),abs(q-exact),sp,resid)<1e-10 and ent>=0
    return dict(fock_dimension=dim,particle_transfer_per_cycle=q,formula_transfer=exact,entropy_per_cycle_kB=ent,stationary_residual=op(again-before),spin_residual=sp,partial_swap_residual=resid,contraction_bound=float(np.sqrt((1-al)*(1-ar))))

def leads():
    errs=[]; maxex=0.; perfect=0.
    for b in [1.,2.,4.,8.,16.]:
        for e in np.linspace(-.9*b,.9*b,81):
            g=surface(float(e),b); x=abs(e)/(2*b); maxex=max(maxex,abs(b*g+1j)-(x+x*x)); sig=b*b*g; gam=-2*sig.imag
            T=gam**2/abs(e-2*sig)**2; perfect=max(perfect,abs(T-1))
        e=.5; errs.append([b,abs(b*surface(e,b)+1j)])
    assert maxex<1e-12 and perfect<1e-12
    return dict(cases=405,max_error_bound_excess=maxex,perfect_chain_residual=perfect,examples=errs)

if __name__=='__main__':
    out=dict(environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__,platform=platform.platform(),seed=20261202),budget=budget(),geometry=geom(),leads=leads(),vibronic=vibrations(),collisions=collisions())
    def clean(v):
        if isinstance(v,dict): return {k:clean(a) for k,a in v.items()}
        if isinstance(v,list): return [clean(a) for a in v]
        if isinstance(v,float) and not np.isfinite(v): return None
        return v
    out=clean(out); (V/'r03_local.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n'); print(json.dumps({**out,'vibronic':{k:v for k,v in out['vibronic'].items() if k!='samples'}},indent=2,allow_nan=False))
