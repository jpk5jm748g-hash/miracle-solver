#!/usr/bin/env python3
"""R17 reproducibility: exact local scar, weak ETH, and Gaussian Bohr filter.
Uses NumPy/SciPy with floating point only for diagonalization; algebraic proofs are in the paper.
"""
import json, math, pathlib
import numpy as np
from scipy.linalg import eigh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=pathlib.Path(__file__).resolve().parent
res={"environment":{"python_numpy":np.__version__,"calculation":"local CPU with NumPy/SciPy (not an external GitHub Actions run)","note":"floating point independent checks, no claim of formal interval verification"}}
rows=[]
for L in range(4,9):
    d=2**L
    H=np.zeros((d,d),dtype=float)
    h0=np.zeros((d,d),dtype=float)
    h1=np.zeros((d,d),dtype=float)
    for s in range(d):
        for i in range(L):
            if (s>>i)&1:
                target=s ^ (1<<((i+1)%L))
                H[target,s]+=1
                if i==0: h0[target,s]+=1
                if i==1: h1[target,s]+=1
    assert np.linalg.norm(H-H.T)<1e-12
    assert np.linalg.norm(H[:,0])<1e-12
    comm=float(np.linalg.norm(h0@h1-h1@h0,ord='fro'))
    var=float(np.trace(H@H)/d)
    assert abs(var-L/2)<1e-11, (L,var)
    E,U=eigh(H,check_finite=True)
    band=np.abs(E)<=L**.75 + 1e-10
    frac=float(band.mean())
    z0=1-2*(np.arange(d)&1)
    diagonal_Z=np.sum((U**2)*z0[:,None],axis=0)
    mc=float(np.mean(diagonal_Z[band]))
    bound=1/(2*math.sqrt(L)-1)
    assert abs(mc)<=bound+1e-10
    assert frac>=1-1/(2*math.sqrt(L))-1e-10
    zbar=(L-2*np.array([s.bit_count() for s in range(d)]))/L
    assert abs(float(np.mean(zbar*zbar))-1/L)<1e-14
    rows.append({"L":L,"hilbert_dim":d,"tr_H2_over_dim":var,
                 "local_commutator_fro":comm,"E_scar":float(H[0,0]),
                 "shell_energy_density_halfwidth":L**(-.25),
                 "shell_fraction":frac,"shell_fraction_lower_bound":1-1/(2*math.sqrt(L)),
                 "shell_Z0":mc,"shell_abs_Z0_upper_bound":bound,
                 "scar_Z0":1.0,"scar_ETH_deviation_lower_bound":1-bound,
                 "weak_ETH_tracial_translation_variance":float(np.mean(zbar*zbar)),
                 "weak_ETH_bound_q1":1/L})
res['scar_tests']=rows

# Qubit Davies near a merged Bohr frequency.
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],dtype=complex)
Z=np.diag([1.,-1.]).astype(complex)
sm=np.array([[0,0],[1,0]],dtype=complex)
sp=sm.conj().T

def D_adj(F,A):
    return F.conj().T@A@F - .5*(F.conj().T@F@A + A@F.conj().T@F)

gamma0=.19; beta=.7; eta=.12
merging=[]
for eps in [0., .5, .1, .02, .001, 1e-6]:
    if eps==0:
        action=gamma0*D_adj(X,X)
    else:
        action=(gamma0*math.exp(beta*eps/2)*D_adj(sm,X)
                + gamma0*math.exp(-beta*eps/2)*D_adj(sp,X))
    coeff=float(np.real(np.trace(X@action)/2))
    if eps>0:
        expected=-gamma0*math.cosh(beta*eps/2)
        assert abs(coeff-expected)<1e-13
    else: assert abs(coeff)<1e-13
    B0=math.exp(-(eps**2)/(2*eta**2))*X
    bs0=float(np.linalg.norm(B0-X,ord=2))
    merging.append({"epsilon":eps,"Davies_adjoint_X_coefficient":coeff,
                    "eta":eta,"Gaussian_B_eta_0_distance_to_X":bs0})
res['near_degeneracy']=merging

nu=np.linspace(-1.2,1.2,1201)
fig,ax=plt.subplots(figsize=(6.7,3.7))
for eps in [0., .10, .28]:
    G=.5*(np.exp(-((nu-eps)/eta)**2)+np.exp(-((nu+eps)/eta)**2))
    ax.plot(nu,G,label=rf'$\epsilon={eps:.2f}$')
    integral=np.trapezoid(G,nu)
    assert abs(integral-math.sqrt(math.pi)*eta)<2e-8, (eps,integral)
ax.set(xlabel=r'Spectral frequency $\nu$',ylabel=r'Normalized tracial weight $G_{\eta}(\nu)$',title=r'Finite-resolution Gaussian transition spectrum ($\eta=0.12$)')
ax.legend()
fig.tight_layout(); fig.savefig(OUT/'r17_gaussian_spectra.png',dpi=160); plt.close(fig)

fig,ax=plt.subplots(figsize=(6.7,3.7))
ax.plot([r['L'] for r in rows],[r['shell_Z0'] for r in rows],marker='o',label=r'Microcanonical band $|E|\leq L^{3/4}$')
ax.plot([r['L'] for r in rows],[r['scar_Z0'] for r in rows],marker='s',label='Exact embedded scar')
ax.plot([r['L'] for r in rows],[r['shell_abs_Z0_upper_bound'] for r in rows],ls='--',label='Certified microcanonical upper bound')
ax.set(xlabel='Spin-chain length $L$',ylabel=r'$\langle Z_0\rangle$',ylim=(-.1,1.15),title='A finite-range noncommuting ETH counterexample')
ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(OUT/'r17_scar_microcanonical.png',dpi=160); plt.close(fig)

# Weighted local Fourier-torus tail example with absolutely summable amplitude.
frequencies=[1.,math.sqrt(2),math.sqrt(3)]
coeff={(i,j,k):math.exp(-.9*(abs(i)+abs(j)+abs(k))) for i in range(-4,5) for j in range(-4,5) for k in range(-4,5)}
summed=sum(abs(v)**2 for v in coeff.values())
tail=sum(abs(v)**2 for ind,v in coeff.items() if max(map(abs,ind))>2)
assert 0<tail<summed
res['torus_fourier_tail']={'finite_test_modes':len(coeff),'total_squared_coeff_norm':summed,
                           'tail_maxnorm_above_2':tail,'statement':'phase-averaged omitted-mode weight is <= this positive sum; finite test only'}

# Finite-volume Gaussian filter perturbation norm bound and complete positivity checks.
def B_filter(H,F,eta,nu):
    E,U=eigh(H)
    Fh=U.conj().T@F@U
    return U@(Fh*np.exp(-((E[:,None]-E[None,:]-nu)**2)/(2*eta**2)))@U.conj().T
Y=np.array([[0,-1j],[1j,0]],dtype=complex)
H0=.33*Z+.21*X
H1=H0 + .04*(.5*Z-.3*Y)
FF=X+.3*Z
et=.37
B0=B_filter(H0,FF,et,.15)
B1=B_filter(H1,FF,et,.15)
errH=float(np.linalg.norm(B0-B1,2))
boundH=2*math.sqrt(2/math.pi)/et*np.linalg.norm(FF,2)*np.linalg.norm(H0-H1,2)
assert errH<=boundH+1e-13
B2=B_filter(H0,FF,et,.21)
errnu=float(np.linalg.norm(B0-B2,2))
boundnu=math.sqrt(2/math.pi)/et*np.linalg.norm(FF,2)*abs(.15-.21)
assert errnu<=boundnu+1e-13
rho=np.array([[.7,.12j],[-.12j,.3]],dtype=complex)
D_B=B0@rho@B0.conj().T -.5*(B0.conj().T@B0@rho+rho@B0.conj().T@B0)
assert abs(np.trace(D_B))<1e-13
res['filter_stability']={"Hamiltonian_perturbation_norm":errH,"proved_upper_bound":boundH,
                         "frequency_perturbation_norm":errnu,"frequency_upper_bound":boundnu,
                         "GKSL_trace_residual":float(abs(np.trace(D_B)))}

# Exact T^3 Haar phase orthogonality, sampled on an exact Fourier quadrature grid.
Omega=np.array([1., math.sqrt(2), math.sqrt(3)])
fmode={(0,0,0):X, (1,0,0):.1*Z,(-1,0,0):.1*Z,
       (0,1,-1):.05*X, (0,-1,1):.05*X}
test_eta=.5; test_nu=.2
filtered={k:B_filter(H0,Fk,test_eta,test_nu-np.dot(k,Omega)) for k,Fk in fmode.items()}
exact_rhs=float(sum(np.real(np.trace(B.conj().T@B))/2 for B in filtered.values()))
quad_total=0.
for i in range(9):
 for j in range(9):
  for k in range(9):
   phases=2*math.pi*np.array([i,j,k])/9
   Bsum=sum(np.exp(1j*np.dot(np.array(m),phases))*Bm for m,Bm in filtered.items())
   quad_total+=float(np.real(np.trace(Bsum.conj().T@Bsum))/2)
quad_total/=9**3
assert abs(quad_total-exact_rhs)<1e-12
res['T3_phase_quadrature']={"finite_Haar_orthogonality_error":abs(quad_total-exact_rhs),
                            "Haar_sum":quad_total,"Fourier_diagonal_sum":exact_rhs}

res['checks_passed']=True
(OUT/'verification_r17.json').write_text(json.dumps(res,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({'scar_tests':[(r['L'],r['tr_H2_over_dim'],r['local_commutator_fro'],r['shell_fraction'],r['shell_Z0']) for r in rows],
                  'davies_near_degenerate':merging,'torus_tail':tail,'status':'PASS'},indent=2))
