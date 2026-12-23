"""R21: exact modular momentum certificates, numerical symmetry-resolved Davies checks.
Finite-field computations use integer arithmetic; numerical grouping is not exact gap certification.
"""
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.sparse.linalg import expm_multiply
from verify_r20 import matrices, symbasis, groups, J, g, h, j, GAMMA, TOL
ROOT=Path(__file__).resolve().parent.parent

# Exact integer arithmetic over F_p (p small enough for int64 products).
def prime(n):
    return n>=2 and all(n%i for i in range(2,math.isqrt(n)+1))
def roots_order(N,p):
    for z in range(2,p):
        if pow(z,N,p)==1 and all(pow(z,i,p)!=1 for i in range(1,N)):
            return z
    raise ValueError('no primitive root')
def trim(a):
    a=list(map(int,a))
    while len(a)>1 and a[-1]==0: a.pop()
    return a
def remainder(a,b,p):
    a=trim(a); b=trim(b)
    ib=pow(b[-1],-1,p)
    while len(a)>=len(b) and a!=[0]:
        i=len(a)-len(b); c=a[-1]*ib%p
        for k,v in enumerate(b): a[i+k]=(a[i+k]-c*v)%p
        a=trim(a)
    return a
def gcd(a,b,p):
    while b!=[0]: a,b=b,remainder(a,b,p)
    return [(x*pow(a[-1],-1,p))%p for x in a]
def charpoly_mod(A,p):
    # Similarity to upper Hessenberg by row/column elimination.
    A=np.array(A,dtype=np.int64)%p; n=len(A)
    for k in range(n-2):
        candidates=np.flatnonzero(A[k+1:,k])
        if len(candidates)==0: continue
        r=k+1+int(candidates[0])
        if r!=k+1:
            A[[r,k+1],:]=A[[k+1,r],:]; A[:,[r,k+1]]=A[:,[k+1,r]]
        inv=pow(int(A[k+1,k]),-1,p)
        for i in range(k+2,n):
            f=int(A[i,k])*inv%p
            if f:
                A[i,:]=(A[i,:]-f*A[k+1,:])%p
                A[:,k+1]=(A[:,k+1]+f*A[:,i])%p
    assert not np.any(np.tril(A,-2))
    ps=[np.array([1],dtype=np.int64)]
    for i in range(n):
        c=np.zeros(i+2,dtype=np.int64); c[1:]=ps[-1]; c[:-1]=(c[:-1]-A[i,i]*ps[-1])%p
        prod=1
        for t in range(i-1,-1,-1):
            prod=prod*int(A[t+1,t])%p
            if not prod: break
            c[:t+1]=(c[:t+1]-(int(A[t,i])*prod%p)*ps[t])%p
        ps.append(c)
    return trim(ps[-1])
def check_charpoly(A,p,c):
    # Deterministic independent evaluation via modular determinant, at several field points.
    n=len(A)
    for x in [0,1,2,7,41]:
        B=(x*np.eye(n,dtype=np.int64)-A)%p; det=1
        for i in range(n):
            r=np.flatnonzero(B[i:,i])
            if len(r)==0: det=0; break
            r=i+int(r[0])
            if r!=i: B[[r,i],:]=B[[i,r],:]; det=-det
            t=int(B[i,i]); det=det*t%p
            for k in range(i+1,n):
                f=int(B[k,i])*pow(t,-1,p)%p
                if f: B[k,i:]=(B[k,i:]-f*B[i,i:])%p
        value=0
        for v in c[::-1]: value=(value*x+v)%p
        assert value==det%p

def momentum_cert(N):
    # Fixed integer Hamiltonian 5H: J=3, g=5, h=2. T rotates bitstrings.
    d=1<<N; rot=lambda a:((a<<1)&(d-1))|(a>>(N-1))
    seen=set(); orbits=[]
    for a in range(d):
        if a in seen: continue
        orb=[a]; b=rot(a)
        while b!=a: orb.append(b); b=rot(b)
        seen.update(orb); orbits.append(orb)
    ps=[]; n=1009
    while len(ps)<3:
        if n%N==1 and prime(n): ps.append(n)
        n+=1
    possible=np.ones((N,N),dtype=bool); checks=[]
    for p in ps:
        root=roots_order(N,p); polys=[]; dims=[]
        for k in range(N):
            z=pow(root,k,p); valid=[o for o in orbits if pow(z,len(o),p)==1]
            reps={o[0]:i for i,o in enumerate(valid)}; dim=len(valid); dims.append(dim)
            H=np.zeros((dim,dim),dtype=np.int64)
            # v_a=sum_j z^{-j}|T^j a>; representative coefficient equals one.
            for c,o in enumerate(valid):
                a=o[0]; zz=[1-2*((a>>i)&1) for i in range(N)]
                H[c,c]=-sum(3*zz[i]*zz[(i+1)%N]+2*zz[i] for i in range(N))
                for r,b in enumerate(o):
                    phase=pow(z,-r,p)
                    for i in range(N):
                        row=reps.get(b^(1<<i))
                        if row is not None: H[row,c]-=5*phase
            H%=p
            cp=charpoly_mod(H,p); assert len(cp)==dim+1 and cp[-1]==1
            check_charpoly(H,p,cp); polys.append(cp)
        assert sum(dims)==d
        # The same complex root at distinct momenta implies resultant zero in Z[zeta_N],
        # hence common factor after every reduction zeta_N -> primitive root.
        edges=[]
        for k in range(N):
            for l in range(k+1,N):
                common=len(gcd(polys[k],polys[l],p))>1
                possible[k,l]&=common; possible[l,k]&=common
                if common: edges.append([k,l])
        checks.append({'p':p,'primitive_root':root,'sector_dimensions':dims,'possible_pairs':edges,'characteristic_polynomials_mod_p_ascending':polys})
    # Exact finite graph maximal clique enumeration; any common energy gives a clique.
    clique=[]
    for mask in range(1,1<<N):
        if mask.bit_count()<=len(clique): continue
        idx=[i for i in range(N) if mask>>i&1]
        if all(possible[i,k] for i in idx for k in idx): clique=idx
    return {'N':N,'primes':ps,'D_N_certified_upper':len(clique),'max_clique_example':clique,
            'remaining_pairs':[[i,k] for i in range(N) for k in range(i+1,N) if possible[i,k]],'reductions':checks}

def run(N):
    H,T,fs=matrices(N); E,V,k,er,tr=symbasis(H,T,N); d=len(E); delta=E[:,None]-E[None,:]
    # Simultaneously diagonalize exact-loss compression in approximate equal-energy/momentum groups.
    sectors=[]
    for eg in groups(E):
        for p in sorted(set(k[eg])):
            ids=eg[k[eg]==p]; sectors.append(ids)
    out={'N':N,'energy_residual':er,'momentum_residual':tr,'temperatures':[]}
    for beta in [.04,.4,1.]:
        W=V.copy(); f0=[V.conj().T@f@V for f in fs]
        Q=sum((f*np.exp(beta*delta/4))@(f*np.exp(-beta*delta/4)) for f in f0)
        for ids in sectors:
            _,U=eigh(Q[np.ix_(ids,ids)]); W[:,ids]=V[:,ids]@U
        f=[W.conj().T@x@W for x in fs]; Q=sum((x*np.exp(beta*delta/4))@(x*np.exp(-beta*delta/4)) for x in f)
        qq=np.diag(Q).real
        probs=np.exp(-beta*(E-E[0])); probs/=probs.sum()
        B=f[1]-np.dot(probs,np.diag(f[1]))*np.eye(d)
        K=(k[:,None]-k[None,:])%N
        good=np.zeros((d,d),bool); weight=np.abs(B)**2*probs[None,:]
        low=GAMMA*N*np.exp(-np.sqrt(2)*beta*j); threshold=low/2
        block_error=0.; row_slack=1e100; diag_slack=1e100; total_spec_bound=0.; bad_weight=0.; num_good=0; num_blocks=0
        largest_size=0; ref_time_err=0.; gap_min=1e100; zero_weight=0.
        # Exact formulas, tested on approximate energy groups only. Treat all zero-transfer zero-frequency block separately.
        for group in groups(delta.ravel()):
            a0,b0=np.unravel_index(group,(d,d)); mu=delta[a0[0],b0[0]]
            for mom in sorted(set(K[a0,b0])):
                sel=K[a0,b0]==mom; a,b=a0[sel],b0[sel]; M=len(a); largest_size=max(largest_size,M); num_blocks+=1
                # Factor gamma0 N uses translation covariance; independently check all-site product.
                C=GAMMA*(np.diag((qq[a]+qq[b])/2)-N*sum(x[np.ix_(a,a)]*x[np.ix_(b,b)].T for x in f[:2]))
                C=(C+C.conj().T)/2
                D=GAMMA*(np.diag((qq[a]+qq[b])/2)-sum(x[np.ix_(a,a)]*x[np.ix_(b,b)].T for x in f))
                block_error=max(block_error,float(np.max(np.abs(C-D))))
                diag=np.diag(C).real; rows=diag-(np.abs(C).sum(axis=1)-np.abs(diag))
                lam=eigh(C,eigvals_only=True)
                row_slack=min(row_slack,float(lam[0]-min(rows)))
                diag_slack=min(diag_slack,float(min(diag)-low))
                if abs(mu)<TOL and mom==0:
                    # For zero frequency use the exact uniform gap, not a diagonal-row certificate.
                    zero_weight+=float(weight[a,b].sum())
                elif min(rows)>=threshold-1e-10:
                    good[a,b]=True; num_good+=1
                else: bad_weight+=float(weight[a,b].sum())
                if abs(mu)>TOL or mom!=0: gap_min=min(gap_min,float(lam[0]))
        # R21 exceptional momentum-count certificate: using computed fourth moments, not imported chi.
        bad=~good
        bn=np.array([len(set(K[:,n][bad[:,n]])) for n in range(d)])
        mean_b=float(probs@bn)
        u=np.array([np.sum(np.abs(B)**2*(K==l),axis=0) for l in range(N)])
        U=float(np.sum(probs[None,:]*u*u))
        bad_total=float(weight[bad].sum()); bound=float(np.sqrt(mean_b*U))
        assert bad_total<=bound+1e-9 and row_slack>=-1e-8 and block_error<1e-8 and diag_slack>=-1e-8
        # One-site eigenstate trace-distance diagnostic in common H,T basis.
        X=f[0]; Z=f[1]; Y=-1j*X@Z # sign irrelevant for distances
        vals=np.array([np.diag(x).real for x in [X,Y,Z]])
        diff=vals-(vals@probs)[:,None]; dist=np.linalg.norm(diff,axis=0)
        e0=float(E@probs); window=np.abs(E-e0)<=1.0
        out['temperatures'].append({'beta':beta,'block_count':num_blocks,'largest_joint_block':largest_size,
            'row_bound_threshold':threshold,'certified_good_joint_blocks_diagnostic':num_good,
            'diag_lower_slack':diag_slack,'gershgorin_slack':row_slack,'all_site_vs_momentum_formula_error':block_error,
            'minimum_nontrivial_block_eigenvalue':gap_min,'bad_weight':bad_total,'bad_momentum_mean':mean_b,
            'data_dependent_bad_weight_bound':bound,'sum_column_fourth_moments':U,
            'zero_momentum_zero_frequency_weight':zero_weight,
            'shell_half_width':1.,'shell_states':int(window.sum()),'shell_gibbs_weight':float(probs[window].sum()),
            'one_site_basis_max_trace_norm':float(max(dist[window],default=0.))})
    return out

def local_eigenoperator_test():
    # Build the linear map [H,B] for an interval inside q+2 open sites.
    # For each fixed real mu, compute residual smallest singular value on traceless support.
    from itertools import product
    I=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1,-1]); Y=np.array([[0,-1j],[1j,0]])
    kron=lambda xs: __import__('functools').reduce(np.kron,xs)
    results=[]
    for q in [1,2,3]:
        N=q+2; D=1<<N; H=np.zeros((D,D),complex)
        for i in range(N):
            for A,c in [(X,g),(Z,h)]: H-=c*kron([A if n==i else I for n in range(N)])
            if i+1<N: H-=J*kron([Z if n in (i,i+1) else I for n in range(N)])
        bs=[kron([I,*ss,I]) for ss in product([I,X,Y,Z],repeat=q)][1:]
        B=np.stack([b.ravel()/np.sqrt(D) for b in bs],axis=1); C=np.stack([(H@b-b@H).ravel()/np.sqrt(D) for b in bs],axis=1)
        ell=1/(2*abs(J))+(1+3*q*j/abs(J))/(2*abs(g)); fac=1+6*q*j*ell
        cq=min(2*q*j,1/(ell*sum(fac**i for i in range(q))))
        minimum=min(float(np.linalg.svd(C-mu*B,compute_uv=False)[-1]) for mu in np.linspace(-4*q*j,4*q*j,61))
        assert minimum>=cq-1e-10
        results.append({'q':q,'sampled_minimum_singular_value':minimum,'proof_lower':cq})
    return results

if __name__=='__main__':
    result={'status':'PASS','environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},
        'parameters':{'J':J,'g':g,'h':h,'gamma0':GAMMA},
        'exact_momentum_certificates':[], 'diagnostic':[], 'local_eigenoperator':[]}
    for N in [4,6,8,10]:
        r=momentum_cert(N); result['exact_momentum_certificates'].append(r); print('modular',N,r['D_N_certified_upper'],flush=True)
    for N in [4,6,8]:
        r=run(N); result['diagnostic'].append(r); print('numeric',N,[(t['beta'],t['bad_weight'],t['all_site_vs_momentum_formula_error']) for t in r['temperatures']],flush=True)
    result['local_eigenoperator']=local_eigenoperator_test()
    (ROOT/'results'/'verification_r21.json').write_text(json.dumps(result,indent=2)+'\n')
    print('local',result['local_eigenoperator'],flush=True); print('PASS',flush=True)
