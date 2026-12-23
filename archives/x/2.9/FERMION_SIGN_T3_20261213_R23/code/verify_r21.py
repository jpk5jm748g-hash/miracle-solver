"""R21 block Poisson amplitude algorithm; finite tests (not asymptotic proof).
Only NumPy/SciPy. Mode order: contiguous blocks, then site, then spin.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.special import logsumexp
from itertools import product
from pathlib import Path
import json, math, sys, time, scipy
rng=np.random.default_rng(20261203)

def annihilators(n):
    d=1<<(2*n); out=[]
    for m in range(2*n):
        a=np.zeros((d,d),complex)
        for k in range(d):
            if k>>m&1: a[k^(1<<m),k]=(-1)**((k&((1<<m)-1)).bit_count())
        out.append(a)
    return out

def counts(n):
    return np.array([(sum(k>>(2*i)&1 for i in range(n)),sum(k>>(2*i+1)&1 for i in range(n))) for k in range(1<<(2*n))])

class Model:
    def __init__(self,blocks,edges,U,beta,p,q):
        self.blocks=blocks;self.n=sum(map(len,blocks)); self.beta=beta;self.p=p;self.q=q
        self.U=np.asarray(U);self.edges=edges
        assert [x for b in blocks for x in b]==list(range(self.n))
        loc={x:(b,i) for b,B in enumerate(blocks) for i,x in enumerate(B)};self.loc=loc
        self.cs=[annihilators(len(B)) for B in blocks]
        self.occ=[counts(len(B)) for B in blocks]
        self.I=[np.eye(1<<(2*len(B)),dtype=complex) for B in blocks]
        self.P=[np.diag((-1.)**c.sum(1)) for c in self.occ]
        H=[]
        for B in blocks:
            diag=[sum(U[x]*((k>>(2*i)&1)-.5)*((k>>(2*i+1)&1)-.5) for i,x in enumerate(B)) for k in range(1<<(2*len(B)))]
            H.append(np.diag(diag).astype(complex))
        self.terms=[]; self.coeff=[]
        for x,y,s,h in edges:
            b,i=loc[x]; c,j=loc[y]
            if b==c:
                v=self.cs[b][2*i+s].conj().T@self.cs[b][2*j+s]
                H[b]+=h*v+h.conjugate()*v.conj().T
            else:
                def global_c(k,i):return [self.P[l] if l<k else self.cs[l][i] if l==k else self.I[l] for l in range(len(blocks))]
                v=[a.conj().T@b for a,b in zip(global_c(b,2*i+s),global_c(c,2*j+s))]
                self.terms.extend([v,[a.conj().T for a in v]]);self.coeff.extend([h,h.conjugate()])
        self.H0=H;self.ev=[eigh(h) for h in H];self.coeff=np.array(self.coeff)
        self.S=float(np.abs(self.coeff).sum()); self.B=self.beta*self.S
        self.probs=np.abs(self.coeff)/self.S if self.S else np.array([])
        self.basis=np.array([k for k in range(1<<(2*self.n)) if sum(k>>(2*i)&1 for i in range(self.n))==p and sum(k>>(2*i+1)&1 for i in range(self.n))==q],dtype=int)
        self.idx=[];off=0
        for B in blocks:
            self.idx.append((self.basis>>off)&((1<<(2*len(B)))-1));off+=2*len(B)
        self.z0=float(self.traceprod(self.prop(beta)).real)
    def prop(self,t):return [(v*np.exp(-t*e))@v.conj().T for e,v in self.ev]
    def traceprod(self,mats,pins=None):
        # Exact structural factorization, numerical local arithmetic.
        dp=np.zeros((self.p+1,self.q+1),complex);dp[0,0]=1
        for b,(A,C) in enumerate(zip(mats,self.occ)):
            vals=A.diagonal();new=np.zeros_like(dp)
            mask=np.ones(len(vals),bool)
            if pins:
                for site,value in pins.items():
                    if self.loc[site][0]==b: mask&=((np.arange(len(vals))>>(2*self.loc[site][1]))&3)==value
            for a,d in product(range(min(len(self.blocks[b]),self.p)+1),range(min(len(self.blocks[b]),self.q)+1)):
                w=vals[mask&(C[:,0]==a)&(C[:,1]==d)].sum()
                new[a:,d:]+=w*dp[:self.p+1-a,:self.q+1-d]
            dp=new
        return dp[self.p,self.q]
    def restricted(self,mats):
        ans=np.ones((len(self.basis),len(self.basis)),complex)
        for A,idx in zip(mats,self.idx):ans*=A[np.ix_(idx,idx)]
        return ans
    def path(self,time,s=1.):
        k=rng.poisson(time*s*self.S); times=np.sort(rng.uniform(0,time,k));
        labs=rng.choice(len(self.coeff),k,p=self.probs) if k else []
        mats=[a.copy() for a in self.I]; phase=1+0j;last=0.
        for t,j in zip(times,labs):
            mats=[a@b@c for a,b,c in zip(self.terms[j],self.prop(t-last),mats)]
            phase*=-self.coeff[j]/abs(self.coeff[j]);last=t
        mats=[a@b for a,b in zip(self.prop(time-last),mats)]
        return np.exp(time*s*self.S)*phase,mats,int(k)
    def direct_H(self,s=1.):
        # independent CAR bit action, not built from block tensor terms.
        d=len(self.basis); inds={k:i for i,k in enumerate(self.basis)}; H=np.zeros((d,d),complex)
        for j,k0 in enumerate(self.basis):
            k=int(k0);H[j,j]=sum(self.U[x]*((k>>(2*x)&1)-.5)*((k>>(2*x+1)&1)-.5) for x in range(self.n))
            for x,y,spin,h in self.edges:
                h=h*(s if self.loc[x][0]!=self.loc[y][0] else 1)
                for a,b,v in [(2*x+spin,2*y+spin,h),(2*y+spin,2*x+spin,h.conjugate())]:
                    if k>>b&1 and not k>>a&1:
                        k1=k^(1<<b);sg=(-1)**((k&((1<<b)-1)).bit_count()+(k1&((1<<a)-1)).bit_count());k2=k1^(1<<a)
                        H[inds[k2],j]+=v*sg
        return H
    def pair(self,a,b,pins=None):
        sa,ma,_=a; sb,mb,_=b
        return sa*sb.conjugate()*self.traceprod([u@v.conj().T for u,v in zip(ma,mb)],pins)

class PositiveBatch:
    def __init__(self,model,paths):
        self.model=model;self.h=len(paths)
        scal=np.array([x[0] for x in paths]);self.scal=scal[:,None]*scal[None,:].conj()/self.h**2
        self.d=[];self.mats=[]
        for i in range(len(model.blocks)):
            mats=np.array([x[1][i] for x in paths]);self.mats.append(mats);self.d.append(np.einsum('iak,jak->ija',mats,mats.conj(),optimize=True))
    def weight(self,pins,in_pins=None):
        m=self.model; h=self.h; dp=np.zeros((h,h,m.p+1,m.q+1),complex);dp[:,:,0,0]=1
        for b,(D,C) in enumerate(zip(self.d,m.occ)):
            if in_pins:
                mask_in=np.ones(len(C),bool)
                for site,val in in_pins.items():
                    if m.loc[site][0]==b:mask_in&=((np.arange(len(C))>>(2*m.loc[site][1]))&3)==val
                mats=self.mats[b][:,:,mask_in]
                D=np.einsum('iak,jak->ija',mats,mats.conj(),optimize=True)
            mask=np.ones(len(C),bool)
            for site,val in pins.items():
                if m.loc[site][0]==b:mask&=((np.arange(len(C))>>(2*m.loc[site][1]))&3)==val
            new=np.zeros_like(dp)
            for a,d in product(range(min(len(m.blocks[b]),m.p)+1),range(min(len(m.blocks[b]),m.q)+1)):
                w=D[:,:,mask&(C[:,0]==a)&(C[:,1]==d)].sum(2)
                new[:,:,a:,d:]+=w[:,:,None,None]*dp[:,:,:m.p+1-a,:m.q+1-d]
            dp=new
        v=np.sum(self.scal*dp[:,:,m.p,m.q]);assert abs(v.imag)<1e-8*max(1,abs(v.real));return float(v.real)
    def sample(self):
        pins={}
        for x in range(self.model.n):
            w=np.maximum(0,[self.weight(pins|{x:a}) for a in range(4)])
            if w.sum()==0: raise ValueError('zero branch')
            pins[x]=int(rng.choice(4,p=w/w.sum()))
        return sum(a<<(2*x) for x,a in pins.items())

def edges_ring():
    return [(x,y,s,-t*np.exp(1j*(1 if s==0 else -1)*phi)) for x,y,t,phi in [(0,1,.95,.4),(1,2,.12,-.6),(2,3,.82,.3),(3,0,.10,1.1)] for s in range(2)]

def main():
    out={'seed':20261203,'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'backend':'local NumPy/SciPy; floating point'}
    m=Model([[0,1],[2,3]],edges_ring(),[8,7,9,6],.85,2,1)
    e,v=eigh(m.direct_H()); A=(v*np.exp(-m.beta*e/2))@v.conj().T; Z=float(np.linalg.norm(A,'fro')**2); pi=np.sum(abs(A)**2,axis=1)/Z
    z0=float(np.exp(-m.beta*eigvalsh(m.direct_H(0))).sum());assert abs(m.z0/z0-1)<1e-12
    # independent CAR boundary matrix check
    T=sum((h*m.restricted(t) for h,t in zip(m.coeff,m.terms)),start=np.zeros_like(A)); assert np.max(abs(T-(m.direct_H()-m.direct_H(0))))<1e-12
    # exact factorized pair contraction, full and pinned
    pairerr=0.; pinerr=0.;boundratio=0.
    for j in range(40):
        a=m.path(m.beta/2); b=m.path(m.beta/2);da=a[0]*m.restricted(a[1]);db=b[0]*m.restricted(b[1]); exact=np.vdot(db,da)
        pairerr=max(pairerr,float(abs(m.pair(a,b)-exact)/max(1,abs(exact))),float(abs(m.pair(a,a)-np.vdot(da,da))/max(1,abs(np.vdot(da,da)))))
        pin={0:j%4};mask=(m.basis&3)==j%4
        pinerr=max(pinerr,float(abs(m.pair(a,b,pin)-np.vdot(db[mask],da[mask]))/max(1,abs(exact))))
        boundratio=max(boundratio,float(np.linalg.norm(da,'fro')**2/(np.exp(m.B)*m.z0)))
    assert max(pairerr,pinerr)<1e-11 and boundratio<=1+1e-12
    mc=[]
    for h in [8,32,128]:
        errors=[]; tv=[]; normerr=[]; sumZ=0; events=0; reps=100
        for j in range(reps):
            AH=np.zeros_like(A)
            for k in range(h):
                a=m.path(m.beta/2);AH+=a[0]*m.restricted(a[1])/h;events+=a[2]
            zh=float(np.linalg.norm(AH,'fro')**2);sumZ+=zh;errors.append(abs(zh/Z-1));normerr.append(np.linalg.norm(AH-A,'fro')**2/Z)
            if zh>0:tv.append(.5*np.abs(np.sum(abs(AH)**2,axis=1)/zh-pi).sum())
        mc.append(dict(h=h,repetitions=reps,paths=h*reps,events=events,mean_abs_relative_Z_error=float(np.mean(errors)),mean_relative_bias=float(sumZ/(reps*Z)-1),mean_relative_HS_squared_error=float(np.mean(normerr)),HS_bound=float(np.exp(m.B)/h),mean_conditional_TV=float(np.mean(tv)),TV_bound=float(min(1,2*np.sqrt(np.exp(m.B)/h)+np.exp(m.B)/h))))
    # Actual pair-contraction occupation sampler (same batch reused, hence conditional draws).
    paths=[m.path(m.beta/2) for _ in range(32)]; batch=PositiveBatch(m,paths);AH=sum((a[0]*m.restricted(a[1]) for a in paths),start=np.zeros_like(A))/len(paths)
    w_exact=np.sum(abs(AH)**2,axis=1);zh=float(w_exact.sum());w_pair=np.array([batch.weight({x:(int(k)>>(2*x))&3 for x in range(m.n)}) for k in m.basis])
    err=float(max(abs(w_exact-w_pair))/zh);assert err<1e-12
    # Pin both boundaries of the positive squared-amplitude distribution.
    joint_err=0.; joint_tests=0
    for i,j in product(range(len(m.basis)),repeat=2):
        if (i*len(m.basis)+j)%13:continue
        o={x:(int(m.basis[i])>>(2*x))&3 for x in range(m.n)}
        inp={x:(int(m.basis[j])>>(2*x))&3 for x in range(m.n)}
        joint_err=max(joint_err,float(abs(batch.weight(o,inp)-abs(AH[i,j])**2)/zh));joint_tests+=1
    assert joint_err<1e-12
    # Precompute conditional masses by the same factorized routine, then repeatedly draw.
    cache={};ids={int(k):i for i,k in enumerate(m.basis)}; hist=np.zeros(len(ids)); draws=4000
    for j in range(draws):
        pins={}
        for x in range(m.n):
            prefix=tuple(pins.values());key=(x,prefix)
            if key not in cache:
                w=np.maximum(0,[batch.weight(pins|{x:a}) for a in range(4)]);cache[key]=w/w.sum()
            pins[x]=int(rng.choice(4,p=cache[key]))
        hist[ids[sum(a<<(2*x) for x,a in pins.items())]]+=1
    # R18 joint positive Kubo integrand: two independent boundary path pieces, two inserted T labels.
    s=.6;u=.31; HH=m.direct_H(s);ee,vv=eigh(HH)
    A1=(vv*np.exp(-m.beta*(1-u)*ee))@vv.conj().T;A2=(vv*np.exp(-m.beta*u*ee))@vv.conj().T
    g=float(np.trace(A1@T@A2@T).real/m.z0)
    est=[]
    for k in range(5000):
        a=m.path(m.beta*(1-u),s);b=m.path(m.beta*u,s);i,j=rng.choice(len(m.coeff),2,p=m.probs)
        mats=[x@y@z@w for x,y,z,w in zip(a[1],m.terms[i],b[1],m.terms[j])]
        val=a[0]*b[0]*m.S**2*m.coeff[i]/abs(m.coeff[i])*m.coeff[j]/abs(m.coeff[j])*m.traceprod(mats)/m.z0
        assert abs(val)<=m.S**2*np.exp(s*m.B)*(1+1e-10)
        est.append(val.real)
    out['four_site']={'p':m.p,'q':m.q,'beta':m.beta,'U':m.U.tolist(),'B':m.B,'dimension':len(m.basis),'Z0':m.z0,'Z_exact':Z,'Z_ratio':Z/m.z0,'pair_error':pairerr,'pinned_pair_error':pinerr,'max_tested_amplitude_bound_ratio':boundratio,'mc':mc,'pair_sampling':{'h':len(paths),'draws_conditional_on_one_batch':draws,'weight_max_abs_error_normalized':err,'joint_pair_tests':joint_tests,'joint_weight_max_abs_error_normalized':joint_err,'batch_TV_from_Gibbs':float(.5*np.abs(w_exact/zh-pi).sum()),'empirical_TV_from_batch':float(.5*np.abs(hist/draws-w_exact/zh).sum())},'kubo':{'s':s,'u':u,'draws':len(est),'exact_normalized_kernel':g,'mc_mean':float(np.mean(est)),'mc_se':float(np.std(est,ddof=1)/np.sqrt(len(est))),'bound':m.S**2*np.exp(s*m.B)}}
    # 2x2x2 periodic simple graph, all axes hopping, blocks along x.
    edges=[]
    for x in range(8):
        for axis in range(3):
            y=x^(1<<axis)
            if x<y:
                for spin in range(2):edges.append((x,y,spin,-([.9,.13,.16][axis])*np.exp(1j*(.17*(x+1)+.23*axis+.11*spin))))
    t=Model([[0,1],[2,3],[4,5],[6,7]],edges,[8]*8,.72,3,2)
    HH=t.direct_H();ee=eigvalsh(HH);Z=float(np.exp(-t.beta*ee).sum());e0=eigvalsh(t.direct_H(0));z0=float(np.exp(-t.beta*e0).sum());assert abs(z0/t.z0-1)<1e-10
    # Nonzero diagonal pair with nontrivial boundary events (condition for this algebraic test only).
    for trial in range(100):
        a=t.path(t.beta/2)
        if a[2] and t.pair(a,a).real>1e-6: break
    else: raise RuntimeError('no nonzero path')
    b=a;aa=a[0]*t.restricted(a[1]);exact=np.vdot(aa,aa);err=float(abs(t.pair(a,b)-exact)/abs(exact));assert err<1e-10
    # Dense symmetric block-Trotter test for odd/even M, no HS equivalence asserted.
    ee0,v0=eigh(m.direct_H(0)); et,vt=eigh(T); block=[]
    for M in [1,2,3,4,8,16]:
        tau=m.beta/M
        X=(v0*np.exp(-tau*ee0/2))@v0.conj().T
        Y=(vt*np.exp(-tau*et))@vt.conj().T
        step=X@Y@X; k=M//2
        F=np.linalg.matrix_power(step,k)
        if M%2: F=F@X@((vt*np.exp(-tau*et/2))@vt.conj().T)
        S=np.linalg.matrix_power(step,M); Zm=float(np.trace(S).real)
        rel=float(np.linalg.norm(F@F.conj().T-S,'fro')/np.linalg.norm(S,'fro'))
        assert rel<1e-12 and Zm>=m.z0*(1-1e-12)
        block.append({'M':M,'factor_relative_error':rel,'Z_M_over_Z0':Zm/m.z0,'relative_error_to_exact_Z':abs(Zm/out['four_site']['Z_exact']-1)})
    out['block_trotter']=block
    out['three_torus']={'sites':8,'geometry':'2x2x2 simple periodic graph','p':t.p,'q':t.q,'sector_dim':len(t.basis),'beta':t.beta,'U':8,'B':t.B,'Z0':t.z0,'Z_exact':Z,'Z_ratio':Z/t.z0,'reference_relative_error':abs(z0/t.z0-1),'nonzero_self_pair_relative_error':err,'self_pair_trace':float(exact.real),'events_in_pair':[a[2],b[2]]}
    assert m.z0<=out['four_site']['Z_exact']*(1+1e-12) and t.z0<=Z*(1+1e-12)
    out['status']='PASS'; print(json.dumps(out,indent=2));Path(__file__).with_name('verify_r21.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
