"""R18 deterministic floating-point verification; not an interval proof.
Runs locally with NumPy/SciPy. Edge splittings are grouped by exact chiral
structure, not a numerical tolerance at exponentially small separations.
"""
import json, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import eigh, svd, expm
from scipy.integrate import solve_ivp
from scipy.special import roots_hermite
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out=Path(__file__).resolve().parent
I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1,-1]).astype(complex)
def op(N, items):
    m=np.array([[1]],complex)
    for j in range(N): m=np.kron(m,items.get(j,I))
    return m

def ssh_modes(L,a,b):
    nA=(L+1)//2; nB=L//2
    T=np.zeros((nA,nB))
    for j in range(nB):
        T[j,j]=a
        if j+1<nA: T[j+1,j]=b
    U,s,Vh=svd(T,full_matrices=True)
    p=U[0,:nB]**2/2
    energies=np.r_[s,-s]
    weights=np.r_[p,p]
    if nA>nB:
        energies=np.r_[energies,0.]; weights=np.r_[weights,U[0,-1]**2]
    assert abs(weights.sum()-1)<1e-12
    return energies,weights,float(s[-1])

def corr(e,p,t,gamma):
    return np.sum(p*np.exp((-2*gamma*(1-p)+1j*e)*t))

def slope(p,gamma): return 2*gamma*(1-np.sum(p*p))

a,b,gamma=.65,1.,.19
w=1-(a/b)**2
tobs=3.0
records={"environment":{"python":platform.python_version(),"numpy":np.__version__,"scipy":scipy.__version__},"a":a,"b":b,"gamma":gamma,"w":w}
# Independent full spin-space Bohr grouping and Heisenberg evolution at small sizes.
full=[]
for L in [4,5,6]:
    H=sum((a if j%2==0 else b)/2*(op(L,{j:X,j+1:X})+op(L,{j:Y,j+1:Y})) for j in range(L-1))
    F=op(L,{0:X}); d=len(F)
    E,V=eigh(H); f=V.conj().T@F@V; gaps=E[:,None]-E[None,:]
    freq=[]; jumps=[]
    for i,j in zip(*np.where(abs(f)>1e-10)):
        nu=gaps[i,j]; match=next((k for k,v in enumerate(freq) if abs(v-nu)<1e-9),None)
        if match is None:
            match=len(freq); freq.append(nu); jumps.append(np.zeros_like(f))
        jumps[match][i,j]=f[i,j]
    reconstruction=np.linalg.norm(sum(jumps)-f)
    assert reconstruction<1e-9
    JJ=[(B,B.conj().T@B) for B in jumps]
    def adj(A):
        ret=1j*(gaps*A)
        for B,Q in JJ: ret+=gamma*(B.conj().T@A@B-.5*(Q@A+A@Q))
        return ret
    e,p,_=ssh_modes(L,a,b)
    dactual=-np.trace(f@adj(f)).real/d
    dexp=slope(p,gamma)
    assert abs(dactual-dexp)<1e-10
    # Direct adjoint propagation, different from the single-particle formula.
    sol=solve_ivp(lambda t,z:adj(z.reshape(d,d)).ravel(),(0,tobs),f.ravel(),rtol=2e-10,atol=2e-12,method='DOP853')
    assert sol.success
    cactual=np.trace(f@sol.y[:,-1].reshape(d,d))/d
    cerr=abs(cactual-corr(e,p,tobs,gamma)); assert cerr<1e-8
    row={"L":L,"slope_full":float(dactual),"slope_formula":float(dexp),"correlation_residual":float(cerr),"reconstruction_residual":float(reconstruction)}
    if L<=5:
        eta=.35
        cross=[]
        for k,B in enumerate(jumps):
            for l,C in enumerate(jumps):
                Cd=C.conj().T
                wkl=gamma*np.exp(-((freq[k]-freq[l])/(2*eta))**2)
                cross.append((wkl,B,Cd,Cd@B))
        def adj_eta(A):
            ret=1j*gaps*A
            for rate,B,Cd,Q in cross:
                ret+=rate*(Cd@A@B-.5*(Q@A+A@Q))
            return ret
        sol_eta=solve_ivp(lambda t,z:adj_eta(z.reshape(d,d)).ravel(),(0,tobs),f.ravel(),rtol=2e-10,atol=2e-12,method='DOP853')
        assert sol_eta.success
        exact_eta=np.trace(f@sol_eta.y[:,-1].reshape(d,d))/d
        fvec=np.sqrt(p)
        Q=np.outer(fvec,fvec)*np.exp(-((e[:,None]-e[None,:])/(2*eta))**2)
        gen=1j*np.diag(e)-2*gamma*(np.eye(L)-Q)
        finite_eta=fvec@expm(tobs*gen)@fvec
        rerr=abs(exact_eta-finite_eta)
        assert rerr<1e-8
        row['filtered_full_correlation_residual']=float(rerr)
    full.append(row)
records['full_spin_checks']=full
# Explicit parity subsequences; tiny singular values are not rounded to exact zero.
sizes=[8,9,16,17,32,33,64,65,128,129,256,257]
rows=[]
for L in sizes:
    e,p,s=ssh_modes(L,a,b)
    rows.append({"L":L,"slope":float(slope(p,gamma)),"correlation":float(corr(e,p,tobs,gamma).real),"min_nonzero_singular_value":s,"max_weight":float(max(p)),"inverse_participation":float(np.dot(p,p))})
oddlim=2*gamma*(1-w*w); evenlim=2*gamma*(1-w*w/2)
records.update({'large_sizes':rows,'odd_slope_limit':oddlim,'even_slope_limit':evenlim,'slope_limit_difference':evenlim-oddlim,'t_observation':tobs,'correlation_limit_difference':w*(np.exp(-2*gamma*(1-w)*tobs)-np.exp(-2*gamma*(1-w/2)*tobs))})
assert abs(rows[-1]['slope']-oddlim)<.003
assert abs(rows[-2]['slope']-evenlim)<.003
# Gaussian Gram coefficients vs independent time-domain Hermite quadrature.
L=6; eta=.45
e,p,_=ssh_modes(L,a,b)
G=np.exp(-((e[:,None]-e[None,:])/(2*eta))**2)
Q=float(p@G@p)
x,wgh=roots_hermite(120)
Qtime=float(np.dot(wgh,abs(np.exp(1j*np.outer(x/eta,e))@p)**2)/np.sqrt(np.pi))
assert abs(Q-Qtime)<1e-11
records['gaussian_gram']={'L':L,'eta':eta,'frequency_value':Q,'time_value':Qtime,'residual':abs(Q-Qtime)}
# Joint scaling path: on even chains eta=epsilon/lambda, and eta=1/sqrt(L).
paths=[]
for L in [16,32,64,128]:
    e,p,s=ssh_modes(L,a,b)
    row={'L':L}
    for ratio in [.1,1.,5.]:
        eta=s/ratio
        # for finite L all nonzero singulars are analytically positive; these
        # sizes avoid zero SVD output. Tiny eta computes Gram, not energy groups.
        gram=np.exp(-np.square((e[:,None]-e[None,:])/(2*eta)))
        actual=2*gamma*(1-p@gram@p)
        limit=2*gamma*(1-.5*w*w*(1+np.exp(-ratio**2)))
        row[str(ratio)]={'slope':float(actual),'limit':float(limit)}
    eta=1/np.sqrt(L)
    gram=np.exp(-np.square((e[:,None]-e[None,:])/(2*eta)))
    row['polynomial_eta']={'eta':float(eta),'slope':float(2*gamma*(1-p@gram@p))}
    paths.append(row)
records['joint_resolution_paths']=paths
# Whole-time correlation using the filtered Majorana generator, compared with
# the asymptotic edge block plus the finite-size bulk spectral integral.
whole=[]
for L in [16,32,64,128]:
    e,p,split=ssh_modes(L,a,b); fvec=np.sqrt(p)
    edge=np.argsort(abs(e))[:2]; bulk=np.setdiff1d(np.arange(L),edge)
    for ratio in [.1,1.,5.]:
        eta=split/ratio
        Q=np.outer(fvec,fvec)*np.exp(-((e[:,None]-e[None,:])/(2*eta))**2)
        gen=1j*np.diag(e)-2*gamma*(np.eye(L)-Q)
        c=fvec@expm(tobs*gen)@fvec
        lam=w/2*(1+np.exp(-ratio**2))
        approx=np.exp(-2*gamma*tobs)*np.sum(p[bulk]*np.exp(1j*e[bulk]*tobs))+w*np.exp(-2*gamma*(1-lam)*tobs)
        whole.append({'L':L,'ratio':ratio,'correlation_real':float(c.real),'finite_bulk_plus_asymptotic_edge':float(approx.real),'difference':float(abs(c-approx))})
records['whole_time_scaling']=whole
# Noncommuting local ETH moment bound and central-shell scar.
# Use log trace mgf of the spatial average; this controls any momentum-basis diagonal.
eth=[]
for L in [4,5,6,7,8]:
    A=0.6*np.kron(X,Z)+0.4*np.kron(Z,I)
    # A = X_j Z_{j+1} and Z_j, translated over the ring.
    B=sum(.6*op(L,{j:X,(j+1)%L:Z})+.4*op(L,{j:Z}) for j in range(L))/L
    ev=eigh(B,eigvals_only=True); M=np.linalg.norm(A,2); m=L//2
    errs=[]
    for s in [0.5,1.,3.,8.]:
        logmgf=np.log(np.exp(s*ev).mean())
        bound=s*s*M*M/(2*m)
        assert logmgf<=bound+1e-12
        errs.append({'s':s,'log_mgf':float(logmgf),'upper':float(bound)})
    H=sum(op(L,{j:(I-Z)/2,(j+1)%L:X}) for j in range(L)); E,V=eigh(H)
    scar=np.zeros(2**L); scar[0]=1
    assert np.linalg.norm(H@scar)<1e-12
    mask=abs(E)<=L**.75
    prob=1-mask.mean()
    bound=min(1.,2*np.exp(-m/(2*np.sqrt(L))))
    assert prob<=bound+1e-12
    eth.append({'L':L,'mgf_checks':errs,'scar_residual':float(np.linalg.norm(H@scar)),'outside_shell_fraction':float(prob),'outside_shell_bound':float(bound)})
records['eth_checks']=eth
# Reproducible visual: parity-sensitive secular rate and Gaussian path dependence.
fig,ax=plt.subplots(figsize=(6.5,3.45))
for parity,marker,label in [(0,'o','even length: split edge pair'),(1,'s','odd length: exact zero mode')]:
    rr=[r for r in rows if r['L']%2==parity]
    ax.plot([r['L'] for r in rr],[r['slope'] for r in rr],marker=marker,label=label)
ax.axhline(evenlim,ls='--',lw=.9,label='even limit'); ax.axhline(oddlim,ls=':',lw=1.2,label='odd limit')
ax.set(xscale='log',xlabel='Number of physical spins $L$',ylabel=r'$-C_L^\prime(0)$',title='One fixed local bath: distinct secular limits')
ax.grid(alpha=.2); ax.legend(fontsize=7); fig.tight_layout(); fig.savefig(out/'r18_ssh_parity.png',dpi=180); plt.close(fig)
fig,ax=plt.subplots(figsize=(6.5,3.45))
x=np.linspace(0,4,160); ax.plot(x,2*gamma*(1-w*w/2*(1+np.exp(-x*x))),label='analytical limit')
for row in paths[-2:]:
    ax.scatter([.1,1,5],[row[str(k)]['slope'] for k in [.1,1.,5.]],s=20,label=f"L={row['L']}")
ax.set(xlabel=r'Edge splitting / resolution $\epsilon_L/\eta$',ylabel=r'Initial decay rate',title='Order-of-limits crossover'); ax.grid(alpha=.2); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(out/'r18_resolution_path.png',dpi=180); plt.close(fig)
(out/'verification_r18.json').write_text(json.dumps(records,indent=2)+'\n')
print(json.dumps({k:records[k] for k in ['w','odd_slope_limit','even_slope_limit','slope_limit_difference','correlation_limit_difference','full_spin_checks','gaussian_gram']},indent=2))
print('R18 numerical checks PASS')
