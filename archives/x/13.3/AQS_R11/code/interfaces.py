"""Additional synthetic tests: shared shots, Gaussian, Fourier/deck, platform reductions, dissipation.
Only real arithmetic theorems are rigorous; tests in this file use floats.
"""
from verify import *
from itertools import product
from scipy.sparse import csr_matrix

def kron_all(xs):
    z=np.ones((1,1),complex)
    for x in xs:z=np.kron(z,x)
    return z

def shared_shots():
    n=3; ws=['XII','IXI','IIX','ZZI','IZZ']; theta=[.18,-.1,.17,.22,-.19];t=.2;M=400_000;alpha=.01
    # Every repetition is simulated jointly: product input axes/signs, output axes,
    # and one full output bit string sampled from its Born distribution.
    rng=np.random.default_rng(82);axes='XYZ'; eig=[eigh(PAULI[x])[1] for x in axes]
    preps=np.array(list(product(range(6),repeat=n)));bases=np.array(list(product(range(3),repeat=n)))
    states=np.stack([kron_all([eig[v//2][:,v%2] for v in a]).ravel() for a in preps],axis=1)
    U=uni(ham(ws,theta),t); evolved=U@states
    table=np.empty((3**n,6**n,2**n))
    for j,a in enumerate(bases):
        V=kron_all([eig[v] for v in a]);pr=abs(V.conj().T@evolved)**2;table[j]=pr.T
    prep_id=rng.integers(len(preps),size=M);basis_id=rng.integers(len(bases),size=M); r=rng.random(M)
    cp=np.cumsum(table[basis_id,prep_id,:],axis=1);out=(cp<r[:,None]).sum(axis=1);out=np.minimum(out,2**n-1)
    signout=2*((out[:,None]>>np.arange(n-1,-1,-1))&1)-1
    pin=preps[prep_id]; pout=bases[basis_id]; rows=[]; f=response(ws,theta,t,probes(ws))
    for w,mu in zip(ws,f):
        S=support(w);i=S[0];a=axes[(axes.index(w[i])+1)%3];q=list(w);q[i]=axes[(axes.index(w[i])+2)%3]
        match=pout[:,i]==axes.index(a)
        for j in S:match&=(pin[:,j]//2==axes.index(q[j]))
        weight=3**(len(S)+1);signed=-np.prod(2*(pin[:,S]%2)-1,axis=1)*signout[:,i];sample=weight*np.where(match,signed,0);estimate=sample.mean();rad=weight*math.sqrt(2*math.log(2*len(ws)/alpha)/M)
        assert abs(estimate-mu)<=rad
        rows.append(dict(pauli=w,shots_shared=M,matched=int(match.sum()),weighted_mean=estimate,exact_mean=mu,abs_error=abs(estimate-mu),hoeffding_radius=rad,confidence=1-alpha))
    write_csv('shared_shots.csv',rows);return {'shots':M,'coefficients':len(rows),'max_error':max(r['abs_error'] for r in rows)}

def geometry_math():
    n,E=graph('T3');K=np.zeros((n,n));
    for i,j in E:K[i,j]=K[j,i]=.3
    K+=np.eye(n)*.2; t=.37; r=np.arange(n,dtype=float)/10
    # Translation invariant convolution on Z_2^3; kernel inversion symmetry.
    eig=np.fft.fftn(K[0].reshape((2,2,2)));a=np.fft.ifftn(np.exp(t*eig)*np.fft.fftn(r.reshape((2,2,2)))).real.ravel();err=float(max(abs(a-expm(t*K)@r)));assert err<1e-12
    adj=K-np.diag(np.diag(K));L=np.diag(adj.sum(axis=1))-adj;sig=.4;S=expm(-sig**2/2*L);b=float(max(abs(S@r-r)));bound=sig**2/2*max(abs(L@r));assert b<=bound+1e-12;assert np.min(S)>=-1e-12;assert max(abs(S.sum(axis=1)-1))<1e-12
    # 2L x W cover of a Mobius strip, unsigned deck quotient via isometry.
    ll=3;W=2;C=np.zeros((2*ll*W,)*2);D=np.zeros_like(C);V=np.zeros((2*ll*W,ll*W))
    for x,y in product(range(2*ll),range(W)):
        i=x*W+y;D[((x+ll)%(2*ll))*W+(W-1-y),i]=1
        for xx,yy in [((x-1)%(2*ll),y),((x+1)%(2*ll),y),(x,1-y)]:C[i,xx*W+yy]=.2
        j=(x%ll)*W+(y if x<ll else W-1-y);V[i,j]=1/math.sqrt(2)
    assert np.max(abs(C@D-D@C))<1e-12
    Q=V.T@C@V;defect=float(np.max(abs(expm(t*C)@V-V@expm(t*Q))));assert defect<1e-12
    return {'T3_FFT_error':err,'Gaussian_bias':b,'Gaussian_bias_bound':bound,'Mobius_deck_exponential_defect':defect}

def platforms():
    n=3;w=lambda i,s:word(n,[(i,s)]); W=lambda i,j,s,r:word(n,[(i,s),(j,r)])
    ident=np.eye(2**n,dtype=complex);ns=[(ident-op(w(i,'Z')))/2 for i in range(n)]
    Om=[.2,.3,.25];ph=[.1,-.2,.4];De=[.07,.09,-.1];pairs=[(0,1,.26),(1,2,.18),(0,2,.025)]
    # Rydberg occupation expansion independently formed.
    R=sum(Om[i]/2*(np.cos(ph[i])*op(w(i,'X'))+np.sin(ph[i])*op(w(i,'Y')))-De[i]*ns[i] for i in range(n))+sum(v*ns[i]@ns[j] for i,j,v in pairs)
    P=sum(Om[i]/2*(np.cos(ph[i])*op(w(i,'X'))+np.sin(ph[i])*op(w(i,'Y')))+(De[i]/2-sum(v/4 for a,b,v in pairs if i in (a,b)))*op(w(i,'Z')) for i in range(n))+sum(v/4*op(W(i,j,'Z','Z')) for i,j,v in pairs)
    e=float(np.linalg.norm(R-P-np.trace(R-P)/2**n*ident,2));assert e<1e-12
    # Exchange written via ladder operators and Pauli basis.
    sp=(X+1j*Y)/2;sm=sp.conj().T
    def put(i,A,j,B):return kron_all([A if k==i else B if k==j else I for k in range(n)])
    S=sum(v*(put(i,sp,j,sm)+put(i,sm,j,sp)) for i,j,v in pairs);Q=sum(v/2*(op(W(i,j,'X','X'))+op(W(i,j,'Y','Y'))) for i,j,v in pairs)
    f=float(np.linalg.norm(S-Q,2));assert f<1e-12
    # Trapped-ion effective XX model including non-nearest-neighbor pair, probe derivative.
    ws=[w(i,'Z') for i in range(n)]+[W(i,j,'X','X') for i,j,v in pairs]; hs=np.r_[De,[v for i,j,v in pairs]]
    g=float(max(abs(response(ws,hs,1e-6,probes(ws))/(2e-6)-hs)));assert g<1e-8
    # Symmetry-constrained LP: parity U=XXX forbids a Z field, reduces its confidence interval.
    Pwords=['XII','ZZI','ZII'];U=op('XXX');M=np.stack([(U@op(v)-op(v)@U).ravel() for v in Pwords],axis=1);Aeq=np.vstack([M.real,M.imag]);c=[0,0,1]
    hi=linprog([-v for v in c],A_eq=Aeq,b_eq=np.zeros(Aeq.shape[0]),bounds=[(-.1,.1)]*3,method='highs');lo=linprog(c,A_eq=Aeq,b_eq=np.zeros(Aeq.shape[0]),bounds=[(-.1,.1)]*3,method='highs');assert hi.success and lo.success and abs(hi.fun)+abs(lo.fun)<1e-12
    return {'Rydberg_expansion_operator_error':e,'superconducting_exchange_expansion_error':f,'trapped_ion_derivative_error':g,'symmetry_LP_forbidden_term_interval':[lo.fun,-hi.fun]}

def lindblad():
    n=3;ws=['XII','IXI','IIX','ZZI','IZZ'];h=np.array([.17,.17,.17,.13,.13]);r=np.array([.003,.001,.002,.004,.001]);H=ham(ws,h);Hd=ham(ws,h+r);D=2**n;ident=np.eye(D);L=np.sqrt(.012)*op('IIZ');L2=L.conj().T@L
    # Column vectorization of density operators.
    G=-1j*(np.kron(ident,Hd)-np.kron(Hd.T,ident))+np.kron(L.conj(),L)-.5*(np.kron(ident,L2)+np.kron(L2.T,ident));rho=np.zeros((D,D),complex);rho[0,0]=1;rows=[]
    # Add dissipative error to error vector with a zero-target local term.
    for t in [.05,.2,.5,1.]:
        rd=(expm(t*G)@rho.reshape(-1,order='F')).reshape(D,D,order='F');u=uni(H,t);rt=u@rho@u.conj().T
        assert abs(np.trace(rd)-1)<1e-12;assert np.min(eigh(rd)[0])>-1e-12
        for obs,ss in [('ZII',[0]),('IIZ',[2]),('ZIZ',[0,2])]:
            actual=abs(np.trace(op(obs)@(rd-rt)));loc,glob,_=ledger(n,ws+['IIZ'],np.r_[h,0],np.r_[r,.012],ss,t);assert actual<=min(loc,glob)+1e-12
            rows.append(dict(time=t,observable=obs,error=actual,local_bound=loc,global_bound=glob))
    write_csv('lindblad_ledger.csv',rows);return {'checks':len(rows),'max_error':max(r['error'] for r in rows)}
if __name__=='__main__':
    ans={'provenance':'executed synthetic floating point interface tests','shared_shots':shared_shots(),'four_geometry_math':geometry_math(),'platform_reductions':platforms(),'lindblad':lindblad()}
    (DATA/'interface_checks.json').write_text(json.dumps(ans,indent=2)+'\n');print(json.dumps(ans,indent=2))
