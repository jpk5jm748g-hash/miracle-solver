#!/usr/bin/env python3
"""R12 full finite parent-gap + 3D Poisson + Maxwell-London + BdG fixed point.
All inputs synthetic/dimensionless, no material calibration or claim of a device MZM.
The certified mathematics uses conservative rational/global bounds, while the
reported eigenvalues are numerical approximations (not interval enclosures).
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from numpy.linalg import norm, solve, eigvalsh

ROOT=Path(__file__).resolve().parent
DIRECTIONS=((1,0,0),(0,1,0),(0,0,1))
nodes=[(x,y,z) for z in range(2) for y in range(2) for x in range(2)]
nindex={p:k for k,p in enumerate(nodes)}
N=len(nodes)
edges=[]; edge_index={}
for p in nodes:
    for ax,delta in enumerate(DIRECTIONS):
        q=tuple(p[j]+delta[j] for j in range(3))
        if q in nindex:
            edge_index[(p,q)]=len(edges)
            edges.append((p,q,ax))
E=len(edges)
G=np.zeros((E,N),dtype=int)
for e,(p,q,_) in enumerate(edges):
    G[e,nindex[p]]=-1;G[e,nindex[q]]=1
faces=[];rows=[]
for p in nodes:
    for a,b in ((0,1),(1,2),(2,0)):
        pa=list(p);pb=list(p);pab=list(p)
        pa[a]+=1;pb[b]+=1;pab[a]+=1;pab[b]+=1
        pa,pb,pab=tuple(pa),tuple(pb),tuple(pab)
        if pa not in nindex or pb not in nindex or pab not in nindex: continue
        row=np.zeros(E,dtype=int)
        row[edge_index[(p,pa)]]+=1
        row[edge_index[(pa,pab)]]+=1
        row[edge_index[(pb,pab)]]-=1
        row[edge_index[(p,pb)]]-=1
        faces.append((p,a,b));rows.append(row)
C=np.array(rows,dtype=int)
assert (N,E,len(faces))==(8,12,6)
assert np.array_equal(C@G,np.zeros((len(faces),N),dtype=int))

# 3-D Dirichlet finite-difference Poisson stiffness on the very same sites.
Apo=6*np.eye(N)
for p,q,_ in edges:
    i,j=nindex[p],nindex[q]
    Apo[i,j]=-1;Apo[j,i]=-1
# For 2x2x2, eigenvalues are 3,5,5,5,7,7,7,9.
assert abs(np.min(eigvalsh(Apo))-3)<1e-13
Kpo=0.009*solve(Apo,np.eye(N))
Llambda=70.0
Lem=C.T@C+Llambda*np.eye(E)
bext=np.array([.060 if (a,b)==(0,1) else (.015 if (a,b)==(1,2) else -.020)
               for (_,a,b) in faces],dtype=float)
# 3 terminal-controlled relative phases plus one reference on each layer.
phase_xy={(0,0):0.0,(1,0):0.21,(1,1):-0.32,(0,1):0.17}
theta=np.array([phase_xy[(x,y)] for x,y,z in nodes])
LM_rhs=C.T@bext+Llambda*(G@theta)

I2=np.eye(2,dtype=complex)
sigx=np.array([[0,1],[1,0]],dtype=complex)
sigy=np.array([[0,-1j],[1j,0]],dtype=complex)
sigz=np.diag([1,-1]).astype(complex)
J=np.array([[0,1],[-1,0]],dtype=complex)
# beta, g and London / electrostatic stiffness chosen so a global Banach
# bound (not an empirical Jacobian estimate) can be verified.
beta=2.0
gpair=0.032
source_eta=np.array([0.320+0.005*z for x,y,z in nodes])
v_gate=np.array([0.017*np.cos(i+1) for i in range(N)])
n_ref=np.full(N,2.0) # 4 electron orbitals per site (wire+parent, spin 2)
mu_wire=0.16;mu_parent=0.07
Vz_wire=0.34;Vz_parent=0.06
t_wire=0.18;t_parent=0.11;rashba=0.035;hybrid=.23
n_elec=4*N
D=2*n_elec
assert D==64

def eid(i,orb,s): return 4*i+2*orb+s

def orient_edge(p,q):
    v=np.zeros(E,dtype=float)
    if (p,q) in edge_index: v[edge_index[(p,q)]]=1.
    elif (q,p) in edge_index: v[edge_index[(q,p)]]=-1.
    else: raise ValueError(('not adjacent',p,q))
    return v

def pathvec(path):
    return sum((orient_edge(p,q) for p,q in zip(path[:-1],path[1:])),np.zeros(E))

def make_bonds(twist):
    bonds=[] # (i,j,2x2 electronic hopping, path vector)
    for z in (0,1):
        ring=[(0,0,z),(1,0,z),(1,1,z),(0,1,z)]
        for p,q in zip(ring[:-1],ring[1:]):
            bonds.append((nindex[p],nindex[q],-t_wire*I2+1j*rashba*sigy,pathvec([p,q])))
        if not twist:
            bonds.append((nindex[ring[3]],nindex[ring[0]],-t_wire*I2+1j*rashba*sigy,
                         pathvec([ring[3],ring[0]])))
        else:
            q=(0,0,1-z)
            bonds.append((nindex[ring[3]],nindex[q],-t_wire*I2+1j*rashba*sigy,
                         pathvec([ring[3],ring[0],q])))
    for p,q,_ in edges:
        bonds.append((nindex[p],nindex[q],-t_parent*I2,pathvec([p,q])))
    return bonds

def h_and_partials(v,a,d,bonds,delta_mu=None,theta_override=None):
    if delta_mu is None: delta_mu=np.zeros(N)
    if theta_override is None: theta_override=theta
    h=np.zeros((n_elec,n_elec),complex)
    pair=np.zeros_like(h)
    dv=[np.zeros_like(h) for _ in range(N)]
    da=[np.zeros_like(h) for _ in range(E)]
    dd=[np.zeros_like(pair) for _ in range(N)]
    for i in range(N):
        wi=slice(4*i,4*i+2);pi=slice(4*i+2,4*i+4)
        h[wi,wi]=(-mu_wire+v[i]+delta_mu[i])*I2+Vz_wire*sigz
        h[pi,pi]=(-mu_parent+v[i])*I2+Vz_parent*sigz
        h[wi,pi]=hybrid*I2;h[pi,wi]=hybrid*I2
        pair[pi,pi]=d[i]*np.exp(1j*theta_override[i])*J
        dv[i][4*i:4*i+4,4*i:4*i+4]=np.eye(4)
        dd[i][pi,pi]=np.exp(1j*theta_override[i])*J
    for i,j,T,p in bonds:
        # Electron hopping within the SAME orbital channel as its entry.
        orb=0 if abs(T[0,0].real-t_wire)<1e-10 or abs(T[0,0].real+t_wire)<1e-10 else 1
        # Distinct wire/parent hop magnitudes fix the orbital unambiguously.
        I=slice(4*i+2*orb,4*i+2*orb+2)
        Q=slice(4*j+2*orb,4*j+2*orb+2)
        B=T*np.exp(-0.5j*(p@a))
        h[I,Q]+=B; h[Q,I]+=B.conj().T
        for e,c in enumerate(p):
            if c:
                tB=-.5j*c*B
                da[e][I,Q]+=tB;da[e][Q,I]+=tB.conj().T
    H=np.block([[h,pair],[pair.conj().T,-h.conj()]])
    dHv=[np.block([[dh,np.zeros_like(h)],[np.zeros_like(h),-dh.conj()]]) for dh in dv]
    dHa=[np.block([[dh,np.zeros_like(h)],[np.zeros_like(h),-dh.conj()]]) for dh in da]
    dHd=[np.block([[np.zeros_like(h),dh],[dh.conj().T,np.zeros_like(h)]]) for dh in dd]
    return H,dHv,dHa,dHd,h

# Rigorous global first/second Fréchet-derivative bounds on H(x), obtained from
# bondwise Frobenius norms (no spectra, grids or finite differences involved).
def global_constants(bonds):
    wire_parent=sum((norm(T,'fro')**2)*(p@p) for i,j,T,p in bonds)
    L1sq=float(8*N+4*N+wire_parent)
    L2=float(.5*sum(norm(T,'fro')*(p@p) for i,j,T,p in bonds))
    M=beta*L1sq/8+math.sqrt(D)*L2/4
    Jnorm=max(float(eigvalsh(Kpo).max()),1/Llambda,gpair/2)
    q=Jnorm*M
    assert L1sq<110 and L2<5 and q<.6,(L1sq,L2,q)
    return L1sq,L2,M,Jnorm,q

# x=(v,a,d) is an unconstrained REAL vector. Pairing phases fixed but
# pairing amplitudes vary. The normal-order term ensures dOmega/dv=n in [0,4].
def grand_grad(x,bonds,delta_mu=None):
    v=x[:N]; a=x[N:N+E]; d=x[N+E:]
    H,dHv,dHa,dHd,h=h_and_partials(v,a,d,bonds,delta_mu)
    vals,U=eigh(H,check_finite=False)
    tH=(U*np.tanh(beta*vals/2))@U.conj().T
    Om=-np.sum(np.logaddexp(beta*vals/2,-beta*vals/2))/(2*beta)+np.trace(h).real/2
    deriv=np.array([-.25*np.trace(tH@dH).real for dH in dHv+dHa+dHd])
    deriv[:N]+=2.0 # derivative of (1/2) Tr h is 2 for four electron levels
    return float(Om),deriv,H,vals

def fixed_point(x,bonds,delta_mu=None,eta_override=None,g_override=None):
    Om,grad,H,vals=grand_grad(x,bonds,delta_mu)
    v=v_gate+Kpo@(grad[:N]-n_ref)
    a=solve(Lem,LM_rhs-grad[N:N+E])
    eta=source_eta if eta_override is None else eta_override
    gp=gpair if g_override is None else g_override
    d=eta-(gp/2)*grad[N+E:]
    return np.r_[v,a,d], (Om,grad,H,vals)

def compute(twist,delta_mu=None):
    bonds=make_bonds(twist)
    L1sq,L2,M,Jnorm,q=global_constants(bonds)
    x=np.r_[v_gate,solve(Lem,LM_rhs),source_eta]
    iterations=0
    for iterations in range(1,1000):
        y,_=fixed_point(x,bonds,delta_mu)
        err=norm(y-x,ord=np.inf)
        x=y
        if err<1.e-13: break
    y,(Om,grad,H,vals)=fixed_point(x,bonds,delta_mu)
    res=float(norm(y-x,ord=2))
    assert res<5.e-12,(res,iterations)
    # independent seed iteration tests the proven uniqueness theorem.
    rng=np.random.default_rng(20261122+int(twist))
    xx=x+0.03*rng.standard_normal(len(x))
    for _ in range(150):xx=fixed_point(xx,bonds,delta_mu)[0]
    assert norm(xx-x)<3e-11
    # Stationarity of the physically correct saddle system.
    statv=norm(x[:N]-v_gate-Kpo@(grad[:N]-n_ref),ord=np.inf)
    stata=norm(Lem@x[N:N+E]-LM_rhs+grad[N:N+E],ord=np.inf)
    statd=norm(2*(x[N+E:]-source_eta)/gpair+grad[N+E:],ord=np.inf)
    herm=norm(H-H.conj().T,ord=2)
    Tx=np.block([[np.zeros((n_elec,n_elec)),np.eye(n_elec)],
                 [np.eye(n_elec),np.zeros((n_elec,n_elec))]])
    phs=norm(Tx@H.conj()@Tx+H,ord=2)
    assert max(statv,stata,statd)<1e-9 and herm<1e-12 and phs<1e-12
    # Local gauge covariance: a->a+Gchi and pair phases theta->theta+chi.
    chi=np.random.default_rng(6123).normal(size=N)*.03
    Hcov=h_and_partials(x[:N],x[N:N+E]+G@chi,x[N+E:],bonds,
                          delta_mu,theta+chi)[0]
    Ue=np.diag(np.repeat(np.exp(0.5j*chi),4))
    Ug=np.block([[Ue,np.zeros_like(Ue)],[np.zeros_like(Ue),Ue.conj()]])
    gauge=norm(Hcov-Ug@H@Ug.conj().T,ord=2)
    assert gauge<2e-12,gauge
    # Independent finite-difference test of the analytic grand-potential
    # gradient and of the first Fréchet derivative of the microscopic BdG.
    du=np.random.default_rng(9122+int(twist)).normal(size=len(x))
    du/=norm(du)
    fd_step=1e-5
    omp=grand_grad(x+fd_step*du,bonds,delta_mu)[0]
    omm=grand_grad(x-fd_step*du,bonds,delta_mu)[0]
    grad_fd_error=abs((omp-omm)/(2*fd_step)-du@grad)
    HHp=grand_grad(x+fd_step*du,bonds,delta_mu)[2]
    HHm=grand_grad(x-fd_step*du,bonds,delta_mu)[2]
    dH_list=h_and_partials(x[:N],x[N:N+E],x[N+E:],bonds,delta_mu)
    analytic_dH=sum((du[i]*dH_i for i,dH_i in enumerate(dH_list[1]+dH_list[2]+dH_list[3])),
                    np.zeros_like(H))
    H_frechet_error=norm((HHp-HHm)/(2*fd_step)-analytic_dH,ord='fro')
    assert grad_fd_error<1e-8 and H_frechet_error<1e-7,(grad_fd_error,H_frechet_error)
    # Exact parent orbital elimination, independent of scalar-field solver.
    wire_idx=[];parent_idx=[]
    for i in range(N):
        wire_idx.extend((4*i,4*i+1));parent_idx.extend((4*i+2,4*i+3))
    wire_idx+= [n_elec+j for j in wire_idx]
    parent_idx+=[n_elec+j for j in parent_idx]
    Hww=H[np.ix_(wire_idx,wire_idx)]
    Hwp=H[np.ix_(wire_idx,parent_idx)]
    Hpp=H[np.ix_(parent_idx,parent_idx)]
    z=.13+.07j
    Gfull=solve(z*np.eye(D)-H,np.eye(D)[:,wire_idx])[wire_idx,:]
    GP=solve(z*np.eye(len(parent_idx))-Hpp,Hwp.conj().T)
    Gschur=solve(z*np.eye(len(wire_idx))-Hww-Hwp@GP,np.eye(len(wire_idx)))
    schur_error=norm(Gfull-Gschur,ord=2)
    assert schur_error<1e-11,schur_error
    # 2-terminal Nambu scattering on two wire orbitals, spin-resolved.
    # columns order: left e(2), right e(2), left h(2), right h(2)
    W=np.zeros((D,8),complex)
    left=nindex[(0,0,0)];right=nindex[(0,0,1)]
    for k,node in enumerate((left,right)):
        for spin in (0,1):
            W[eid(node,0,spin),2*k+spin]=math.sqrt(.035)
            W[n_elec+eid(node,0,spin),4+2*k+spin]=math.sqrt(.035)
    Cw=W@W.conj().T
    R=solve(-H+1j*Cw,W)
    S=np.eye(8,dtype=complex)-2j*W.conj().T@R
    unit=norm(S.conj().T@S-np.eye(8),ord=2)
    # spin-resolved left lead: e_L rows 0:2, hole_L 4:6 and e_L columns 0:2
    ree=S[0:2,0:2];rhe=S[4:6,0:2]
    GLL=float(2.-norm(ree,'fro')**2+norm(rhe,'fro')**2)
    assert unit<1e-10 and GLL>-1e-9
    return dict(bonds=bonds,x=x,L1sq=L1sq,L2=L2,M=M,Jnorm=Jnorm,q=q,
                residual=res,iters=iterations,Om=Om,H=H,gap=float(np.min(abs(vals))),
                dmin=float(x[N+E:].min()),dmax=float(x[N+E:].max()),
                vmin=float(x[:N].min()),vmax=float(x[:N].max()),
                herm=herm,phs=phs,gauge=gauge,statv=statv,stata=stata,statd=statd,
                Sunit=unit,GLL=GLL,chi=chi,grad_fd_error=grad_fd_error,
                H_frechet_error=H_frechet_error,schur_error=schur_error)

def nsumm(out):
    return {k:(float(v) if isinstance(v,(np.floating,float)) else int(v))
            for k,v in out.items() if k in ('L1sq','L2','M','Jnorm','q','residual','iters','Om',
              'gap','dmin','dmax','vmin','vmax','herm','phs','gauge','statv','stata','statd',
              'Sunit','GLL','grad_fd_error','H_frechet_error','schur_error')}

def main():
    results={}
    for twisted in (False,True):
        r=compute(twisted)
        name='exchange' if twisted else 'ordinary'
        results[name]=nsumm(r)
        print(name, 'gap',r['gap'],'GLL',r['GLL'],'q',r['q'],
              'residual',r['residual'],'iterations',r['iters'])
        # Uniform Gaussian chemical-potential error theorem. Disorder enters
        # ONLY the wire onsite h and the normal-order trace has constant shift.
        L1=math.sqrt(110.) # conservative bound valid for either seam
        qsafe=.6
        Jmax=.016
        sensitivity=(beta*Jmax*L1)/(4*(1-qsafe))
        eps=.001
        sigma=.0002
        Pbound=1-2*N*math.exp(-eps**2/(2*sigma**2))
        x_bound=sensitivity*math.sqrt(N)*eps
        H_bound=eps+L1*x_bound
        gap_bound=r['gap']-H_bound
        results[name]['gaussian_error']={
            'sigma':sigma,'epsilon':eps,'probability_lower':Pbound,
            'joint_fixedpoint_l2_error_upper':x_bound,
            'bdg_operator_error_upper':H_bound,
            'conditional_gap_lower_from_numerical_base':gap_bound}
        assert Pbound>.999 and gap_bound>0,(Pbound,gap_bound)
        # A deterministic sample verifies the nonperturbative theorem's
        # implication, but does not constitute a proof of the norm constants.
        dmu=np.random.default_rng(417).normal(0,sigma,N)
        rp=compute(twisted,dmu)
        delta_x=norm(rp['x']-r['x'])
        delta_H=norm(rp['H']-r['H'],ord=2)
        sample_H_bound=float(np.max(abs(dmu))+L1*sensitivity*norm(dmu))
        assert delta_x<=sensitivity*norm(dmu)+2e-11
        assert delta_H<=sample_H_bound+1e-11
        results[name]['sample']={
            'max_abs_delta_mu':float(np.max(abs(dmu))),
            'fixedpoint_l2_shift':float(delta_x),
            'bdg_operator_shift':float(delta_H),
            'norm_perturbation_bound':sample_H_bound,
            'disordered_gap':rp['gap']}
    # Source-free, NON-contractive branch. This is a numerical stationary point,
    # not the subject of the global contraction theorem.
    spontaneous_gp=2.8
    no_eta=np.zeros(N)
    sbonds=make_bonds(False)
    sx=np.r_[v_gate,solve(Lem,LM_rhs),np.full(N,1.1)]
    for k in range(1,801):
        sy,_=fixed_point(sx,sbonds,eta_override=no_eta,g_override=spontaneous_gp)
        nextx=.7*sy+.3*sx
        diff=norm(nextx-sx,ord=np.inf)
        sx=nextx
        if diff<1e-13:break
    sxnext,(_,sgrad,sH,svals)=fixed_point(
        sx,sbonds,eta_override=no_eta,g_override=spontaneous_gp)
    spont_res=float(norm(sxnext-sx))
    assert spont_res<1e-10 and sx[N+E:].min()>.05,(spont_res,sx[N+E:])
    # The normal branch remains a fixed point at zero anomalous amplitude.
    nx=np.r_[v_gate,solve(Lem,LM_rhs),np.zeros(N)]
    for _ in range(150):
        ny,_=fixed_point(nx,sbonds,eta_override=no_eta,g_override=spontaneous_gp)
        ny[N+E:]=0
        nx=ny
    nfp,_=fixed_point(nx,sbonds,eta_override=no_eta,g_override=spontaneous_gp)
    assert norm(nfp-nx)<1e-10
    results['source_free_branch']={'g':spontaneous_gp,'beta':beta,
        'min_positive_pair_amplitude':float(sx[N+E:].min()),
        'max_positive_pair_amplitude':float(sx[N+E:].max()),
        'positive_branch_fixedpoint_residual':spont_res,
        'positive_branch_gap':float(np.min(abs(svals))),
        'iterations':int(k),'normal_branch_residual':float(norm(nfp-nx)),
        'status':'numerical stationary branch only; not globally unique or interval certified'}
    print('source-free positive stationary branch:',
          'gap',results['source_free_branch']['positive_branch_gap'],
          'min d',results['source_free_branch']['min_positive_pair_amplitude'])
    results['shared']={'grid':[2,2,2],'n_sites':N,'n_links':E,'n_plaquettes':len(faces),
        'bdg_dimension':D,'poisson_min_eigenvalue':float(eigvalsh(Apo)[0]),
        'poisson_K_max_eig':float(eigvalsh(Kpo)[-1]),
        'pairing_g':gpair,'temperature_beta':beta,
        'london_lambda':Llambda,'analytic_global_q_upper':.6,
        'assumption':'fixed phase biases; external pairing source; synthetic inputs; finite mean-field model'}
    outfile=ROOT/'r12_results.json'
    outfile.write_text(json.dumps(results,indent=2)+'\n')
    print('PASS',outfile)
if __name__=='__main__':main()
