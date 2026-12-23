"""R04: exact group certificates + independent local matrix and optical-envelope checks.
No hardware observations; no external solver. Run with OPENBLAS_NUM_THREADS=1.
"""
from pathlib import Path
import itertools as it, math, json, platform
from fractions import Fraction as F
import numpy as np
import sympy as sy
root=Path(__file__).parent
rng=np.random.default_rng(20261202)
# Pauli quotient index 4*c+t, single-qubit indices I,X,Z,Y (XOR group law).
a,b,c=1,10,9
basis=[(a if k&1 else 0)^(b if k&2 else 0)^(c if k&4 else 0) for k in range(8)]
assert len(set(basis))==8
D=[F(0)]*16
for x,v in [(0,F(1,2)),(a,F(1,2)),(b,-F(1,2)),(c,-F(1,2))]:D[x]=v
s=[F(0)]*16
for x,v in zip(basis,[1,1,-1,F(1,3),-1,F(1,3),-F(1,3),-F(1,3)]):s[x]=F(v)
score=[sum(s[x]*D[x^j] for x in range(16)) for j in range(16)]
assert score[0]==2 and min(score)==-F(2,3)
q=[F(0)]*16
for k in [2,3,4,5]:q[basis[k]]=F(1,6)
q[basis[7]]=F(1,3)
assert sum(q)==1 and q[0]==0
assert [sum(q[j]*D[x^j] for j in range(16)) for x in range(16)]==[-v/3 for v in D]
epsilon=sy.symbols('epsilon',nonnegative=True)
assert sy.expand(2*(1-epsilon)-2*epsilon/3)==2-8*epsilon/3
# fixed robust measurement and matching adversarial distribution (exact fractions)
for k in range(76):
    e=F(k,100); r=[e*v for v in q];r[0]=1-e
    delta=[sum(r[j]*D[x^j] for j in range(16)) for x in range(16)]
    assert sum(abs(v) for v in delta)==2-8*e/3
    assert sum(s[x]*delta[x] for x in range(16))==2-8*e/3
# Pauli operators, direct output/process contraction with two Bell references.
I=np.eye(2,dtype=complex);X=np.array([[0,1],[1,0]],complex);Z=np.diag([1,-1]).astype(complex);Y=np.array([[0,-1j],[1j,0]])
pa=[I,X,Z,Y];joint=[np.kron(u,v) for u in pa for v in pa]
P=(X+Y)/np.sqrt(2);Q=(X-Y)/np.sqrt(2)
pairs=[(X,X),(Y,Y),(X,I),(I,X),(P,Q),(Q,P),(Y,Z),(Z,Y)]
labels=[0,0,a,a,b,b,c,c]
phi=np.eye(4).reshape(-1)/2
bells=np.array([(np.kron(U,np.eye(4))@phi) for U in joint]);pi=np.array([np.outer(v,v.conj()) for v in bells])
assert np.max(abs(bells@bells.conj().T-np.eye(16)))<1e-14
w0=np.zeros((2,)*8);w1=w0.copy()
for r,h,k in it.product(range(2),repeat=3):
    w0[r,h,h,k,0,k,0,r]=.5
    w1[h,k,r,h,1,k,1,r]=.5
w=(w0+w1).reshape(16,16)
assert abs(np.linalg.norm(w)**2-4)<1e-14
ws=np.array([(w@np.kron(U,np.eye(4)).T).reshape(-1) for U in joint])
vec=lambda A:A.T.reshape(-1)
base=[np.eye(4)/2]+[np.kron(u,v) for u in pa for v in pa[1:]]
mu_p=np.zeros(16);mu_p[[0,a]]=.5
mu_m=np.zeros(16);mu_m[[b,c]]=.5
conv=lambda r,t:np.array([sum(r[j]*t[x^j] for j in range(16)) for x in range(16)])
Dnum=np.array(D,float); snum=np.array(s,float)
qnum=np.array(q,float)
normalization=direct=score_err=robust_err=twirl_err=0.; min_eig=0.; examples=[]
for idx,r in enumerate([np.eye(16)[0],.9*np.eye(16)[0]+.1*qnum,.25*np.eye(16)[0]+.75*qnum]+[rng.dirichlet(np.ones(16)) for _ in range(10)]):
    eta=.97 if idx==1 else 1.
    W=np.einsum('g,gi,gj->ij',r,ws,ws.conj()).reshape(16,16,16,16)
    Wv=np.zeros((16,17,16,17),complex)
    Wv[:,:16,:,:16]=eta*W;Wv[:,16,:,16]=(1-eta)*np.trace(W,axis1=1,axis2=3)
    mat=Wv.reshape(272,272);min_eig=min(min_eig,float(np.linalg.eigvalsh(mat)[0]))
    WC=np.trace(Wv,axis1=1,axis2=3)
    for i,A in enumerate(base):
        for j,B in enumerate(base):
            normalization=max(normalization,float(abs(np.trace(WC@np.kron(A.T,B.T))-(1 if i==j==0 else 0))))
    d=conv(r,Dnum); E=np.einsum('g,gij->ij',(1+np.sign(d))/2,pi)
    Er=np.einsum('g,gij->ij',(1+snum)/2,pi)
    Ev=np.zeros((17,17),complex);Erv=Ev.copy();Ev[:16,:16]=E;Erv[:16,:16]=Er;Ev[16,16]=Erv[16,16]=.5
    pactual=pr=0.
    for j,((A,B),g) in enumerate(zip(pairs,labels)):
        v=np.kron(vec(A),vec(B));rho=np.einsum('i,iajb,j->ab',v,Wv,v.conj())
        ref=np.zeros((17,17),complex);ref[:16,:16]=eta*np.einsum('g,gij->ij',r[np.arange(16)^g],pi);ref[16,16]=1-eta
        direct=max(direct,float(np.max(abs(rho-ref))))
        pactual+=np.trace((Ev if j<4 else np.eye(17)-Ev)@rho).real/8
        pr+=np.trace((Erv if j<4 else np.eye(17)-Erv)@rho).real/8
    pred=.5+eta*np.linalg.norm(d,1)/4; predrob=.5+eta*(snum@d)/4
    score_err=max(score_err,abs(pactual-pred));robust_err=max(robust_err,abs(pr-predrob))
    if idx<3:examples.append(dict(error=1-float(r[0]),survival=eta,optimal_score=pred,fixed_robust_score=predrob))
    if idx==1: np.savez_compressed(root/'r04_correlated_process.npz',W=mat,pauli_noise=r,robust_effect=Erv,optimal_effect=Ev,delta=d,pauli_labels=labels,subgroup=basis,adversary=qnum)
assert max(normalization,direct,score_err,robust_err,-min_eig)<1e-11
# Independently twirl arbitrary random CPTP maps. Choi diagonal = Pauli probabilities.
for _ in range(8):
    z=rng.normal(size=(12,4))+1j*rng.normal(size=(12,4));v=np.linalg.qr(z)[0];ks=v.reshape(3,4,4)
    r=np.array([sum(abs(np.trace(U.conj().T@k)/4)**2 for k in ks) for U in joint])
    assert abs(r.sum()-1)<1e-12
    z=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));rho=z@z.conj().T;rho/=np.trace(rho)
    noise=lambda M:sum(k@M@k.conj().T for k in ks)
    out=sum(U.conj().T@noise(U@rho@U.conj().T)@U for U in joint)/16
    ref=sum(p*U@rho@U.conj().T for p,U in zip(r,joint))
    twirl_err=max(twirl_err,float(np.max(abs(out-ref))))
assert twirl_err<1e-12
# Free-amplitude multi-order Fourier decoding, with common erasure. Exact example.
G=sy.Matrix([[1,1,0],[1,1,0],[0,0,1]])
assert G.eigenvals()=={2:1,0:1,1:1}
assert sum(G)/9==sy.Rational(5,9)
# Random kernels generated from correlated environment vectors and survival amplitudes.
multires=0.;multibound=0.; multi=[]
for m in [2,3,4,6,8]:
    for _ in range(10):
        z=rng.normal(size=(m,4))+1j*rng.normal(size=(m,4));z/=np.linalg.norm(z,axis=1)[:,None];z*=np.sqrt(rng.random(m))[:,None]
        K=z@z.conj().T;diag=K.diagonal().real;B=K+np.diag(1-diag)
        eig,V=np.linalg.eigh(B);amp=V[:,-1].conj();readout=np.ones(m)/np.sqrt(m)
        rho=amp[:,None]*K*amp.conj()[None,:];p=(readout.conj()@rho@readout).real+(1-np.trace(rho).real)/m
        multires=max(multires,abs(p-eig[-1]/m))
        # Arbitrary covariant measurement seed: sample Gram and amplitudes.
        h=rng.normal(size=(m,3))+1j*rng.normal(size=(m,3));h/=np.linalg.norm(h,axis=1)[:,None];H=h@h.conj().T
        x=rng.normal(size=m)+1j*rng.normal(size=m);x/=np.linalg.norm(x)
        test=np.trace(H@(x[:,None]*B*x.conj()[None,:])).real/m
        multibound=max(multibound,test-eig[-1]/m)
        if len(multi)<5:multi.append(dict(m=m,success=float(p)))
assert max(multires,multibound)<1e-12
# Gaussian differential spectral phase integral vs independent Gauss-Hermite quadrature.
# x standard normal, parameters in dimensionless units u=delta_tau*sigma, v=D*sigma^2.
x,wgh=np.polynomial.hermite.hermgauss(120);quaderr=0.
for u,v in it.product([0,.1,.5,1.],[0,.1,.25,.5]):
    direct_g=np.sum(wgh*np.exp(1j*(np.sqrt(2)*u*x+v*x*x)))/np.sqrt(np.pi)
    exact=(1-1j*v)**(-.5)*np.exp(-u*u/(2*(1-1j*v)))
    quaderr=max(quaderr,abs(direct_g-exact))
assert quaderr<1e-12
# Illustrative dimensional tolerance, NOT an apparatus measurement.
eta=.98; phase_sd=.10; h_ps=20.; zguard=3.; sigma=zguard/(2*h_ps*1e-12); g_req=(1+1/math.sqrt(2))/eta-1
Dmax=math.sqrt((math.exp(-phase_sd**2/2)/g_req)**4-1)/sigma**2
# Full propagation guard: each branch has its own quadratic spectral phase.
# Units ps and ps^2; spectral variance in ps^-2.
h=20.;z_guard=3.;H=(h/z_guard)**2;D0=20.;D1=-20.;Da=max(abs(D0),abs(D1));Dd=D0-D1
assert H>=Da
sm=1/(2*(H+math.sqrt(H*H-Da*Da)));sp=1/(2*(H-math.sqrt(H*H-Da*Da)))
assert abs(1/(4*sm)+Da*Da*sm-H)<1e-12
assert abs(1/(4*sp)+Da*Da*sp-H)<1e-12
vis=math.exp(-phase_sd**2/2)*(1+Dd*Dd*sm*sm)**(-.25)
full_score=.5+eta*(1+vis)/4
svar,DD,tt=sy.symbols('s D tau',real=True)
ln=-sy.log(1+DD**2*svar**2)/4-tt**2*svar/(2*(1+DD**2*svar**2))
assert sy.simplify(-2*(1+DD**2*svar**2)**2*sy.diff(ln,svar)-(DD**4*svar**3-tt**2*DD**2*svar**2+DD**2*svar+tt**2))==0
# Finite forward-only hub: exact single-excitation transfer operator in every address block.
# At kappa*t=pi/2, exp(-i theta X)=-iX on its two-mode subspace.
hub_res=0.;hub_checks=0
for N in range(2,8):
    for j in range(1,N+1):
        Hmat=np.zeros((N+1,N+1));Hmat[0,j]=Hmat[j,0]=1
        vals,vs=np.linalg.eigh(Hmat);U=(vs*np.exp(-1j*math.pi*vals/2))@vs.T
        x0=np.eye(N+1)[:,0];xj=np.eye(N+1)[:,j]
        hub_res=max(hub_res,float(np.max(abs(U@x0+1j*xj))),float(np.max(abs(U@U@x0+x0))))
        hub_checks+=1
assert hub_res<1e-12
result=dict(python=platform.python_version(),numpy=np.__version__,sympy=sy.__version__,exact_group_dual='PASS',exact_adversary='PASS',exact_grid_fraction_checks=76,exact_subgroup=basis,robust_shift_scores=[str(v) for v in score],pauli_error_threshold=3*(2-math.sqrt(2))/16,process_dimension=272,normalization_max_residual=normalization,process_direct_max_residual=direct,optimal_score_max_residual=score_err,robust_score_max_residual=robust_err,minimum_sampled_eigenvalue=min_eig,twirl_max_residual=twirl_err,examples=examples,free_amplitude_rayleigh_max_residual=multires,random_covariant_bound_violation=multibound,exact_nonuniform_example={'fixed_uniform':'5/9','free_amplitude':'2/3'},multimode_examples=multi,gaussian_overlap_quadrature_max_residual=quaderr,illustrative_tolerance={'eta':eta,'phase_sd_rad':phase_sd,'guard_ps':h_ps,'guard_sigma_multiple':zguard,'sigma_rad_per_s':sigma,'Dmax_ps_squared':Dmax/1e-24,'required_visibility':g_req},full_propagation_guard={'D0_ps2':D0,'D1_ps2':D1,'guard_ps':h,'spectral_variance_ps_minus2':sm,'maximum_visibility':vis,'predicted_success':full_score},hub_transfer_max_residual=hub_res,hub_address_blocks=hub_checks,exact_dispersion_derivative='PASS',external_solver='None; exact group algebra and basic local NumPy/SymPy; no hardware or external execution.')
(root/'verification_r04.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
