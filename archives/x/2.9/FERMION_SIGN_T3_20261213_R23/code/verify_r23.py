"""Independent small-size checks of unclipped R23 recursion.
Run: OPENBLAS_NUM_THREADS=1 python code/verify_r23.py
The four-site regression uses fixed good perturbed partition tables and small
budgets. The two-site test computes the exact second moment of the path law
by a replica generator (floating-point expm), and uses a specified root budget.
No specialist solver or claim of formal verification.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy, math, json, sys, time
from scipy.linalg import expm
from itertools import product
from pathlib import Path
import verify_r22 as r22
rng=np.random.default_rng(20261213); r22.rng=rng
stats={'paths':0,'max_alloc_sum':0.,'max_tree_contraction_error':0.}
def build(R,q,tt,oo,hroot,hchild,normalizer=None):
    D,qo=R.d(q,tt,oo); D=D if normalizer is None else normalizer
    if not R.children:return r22.Tree(R.n,q,qo,leaf=R.query(q,tt,oo)/D)
    terms=[]
    for _ in range(hroot):
        tn,on,phase=r22.path(R,tt,oo);stats['paths']+=1
        al=r22.allocations(R,q,tn,on,D)
        stats['max_alloc_sum']=max(stats['max_alloc_sum'],sum(a[-1]**2 for a in al))
        for qa,qb,oa,ob,w in al:
            a=build(R.children[0],qa,tn,oa,hchild,hchild)
            b=build(R.children[1],qb,tn,ob,hchild,hchild)
            terms.append((math.exp(R.S*sum(tt))*phase*w/hroot,a,b))
    return r22.Tree(R.n,q,qo,terms=terms) # deliberately no clipping

def two_site():
    # Independent CAR matrix and explicit replica generator.  Sector (1,1).
    beta=.8;t=.08;U=[7.,9.];R=r22.Region([0,1],[(0,1,0,-t),(0,1,1,-t)],U,beta)
    q=(1,1);basis=R.basis(q);H=R.ham(q);d=len(H);tau=beta/2
    diag=np.diag(H).real;H0=np.diag(diag);S=R.S;B=beta*S
    ops=[(h,r22.kron(op)[np.ix_(basis,basis)]) for h,op in R.cut]
    assert np.max(abs(H-H0-sum(h*O for h,O in ops)))<1e-14
    D=math.sqrt(R.ztrue(q));A=expm(-tau*H)/D
    # For vec(Y) norm, use E(Y* tensor Y).  Poisson intensity S; factor e^(2 tau S).
    G=-np.kron(H0.conj(),np.eye(d))-np.kron(np.eye(d),H0)+sum(abs(h)*np.kron(O.conj(),O) for h,O in ops)+S*np.eye(d*d)
    Gexp=expm(tau*G)
    # sum over i,j |Y_ij|^2 = sum over rows (i,i), cols (j,j) of Y* tensor Y.
    ix=np.arange(d)*(d+1);second=float(Gexp[np.ix_(ix,ix)].real.sum()/D**2)
    variance=second-np.linalg.norm(A)**2
    assert variance>=-1e-12 and second<=16*math.exp(B)
    eta=.25;h=int(math.ceil(16*math.exp(B)/eta**2));batches=32
    def one_path():
        k=int(rng.poisson(S*tau));times=np.sort(rng.uniform(0,tau,k));labs=rng.choice(len(ops),k,p=[abs(c)/S for c,_ in ops]);v=np.eye(d,dtype=complex);last=0.
        for time_,j in zip(times,labs):
            c,O=ops[j];v=(-c/abs(c))*O@(np.exp(-(time_-last)*diag)[:,None]*v);last=time_
        return math.exp(S*tau)/D*(np.exp(-(tau-last)*diag)[:,None]*v)
    errs=[];means=[]
    for _ in range(batches):
        Y=sum((one_path() for _ in range(h)),np.zeros_like(A))/h
        errs.append(float(np.linalg.norm(Y-A)**2));means.append(Y)
    # exact second-moment identity for expected MSE, not a statistical test of proof.
    result={'beta':beta,'U':U,'t':t,'B':B,'h':h,'batches':batches,'paths':h*batches,'second_moment_exact_numerical':second,'theorem_upper':16*math.exp(B),'variance_exact_numerical':variance,'expected_MSE':variance/h,'empirical_MSE':float(np.mean(errs)),'mean_operator_error':float(np.linalg.norm(np.mean(means,axis=0)-A)),'max_observed_RMS_error':float(math.sqrt(max(errs))),'theoretical_RMS_target':eta}
    return result

def trotter():
    # Symmetric product second-order log bound; physical measurement TV.
    R=r22.Region([0,1,2],[(0,1,0,-.3*np.exp(.2j)),(1,2,1,-.4),(2,0,0,-.2)],[4.,5.,6.],.8);q=(2,1);H=R.ham(q);V=np.diag(np.diag(H));K=H-V;L=np.linalg.norm(K,2)+np.linalg.norm(V,2);beta=R.beta
    G=expm(-beta*H);Z=np.trace(G).real;p=np.diag(G).real/Z;out=[]
    for M in (32,64,128,256):
        tau=beta/M
        if tau*L>1/8:continue
        W=expm(-tau*V/2)@expm(-tau*K)@expm(-tau*V/2);e,U=np.linalg.eigh(W);HM=(U*(-np.log(e)/tau))@U.conj().T
        GM=expm(-beta*HM);ZM=np.trace(GM).real;pm=np.diag(GM).real/ZM
        logerr=abs(math.log(ZM/Z));tv=float(.5*abs(pm-p).sum());bound=2*(beta*L)**3/M**2
        assert logerr<=bound+1e-12 and tv<=math.sqrt(bound)+1e-12
        out.append({'M':M,'log_error':logerr,'log_bound':bound,'occupation_TV':tv,'TV_bound':math.sqrt(bound),'log_operator_error':float(np.linalg.norm(tau*(HM-H),2))})
    return {'L':L,'beta':beta,'rows':out}

def main():
    start=time.time();beta=.82;n=4;U=[8.,6.,9.,7.];edges=[]
    for i,j,phase in [(0,1,.2),(1,2,-.4),(2,3,.3),(3,0,.6)]:
        for s in range(2):edges.append((i,j,s,-.12*np.exp(1j*phase*(1 if s==0 else -1))))
    R=r22.Region(list(range(n)),edges,U,beta);q=(2,1);tt=(beta/2,)
    def pert(R):
        for cq in product(range(R.n+1),repeat=2):R.tab[cq]=R.ztrue(cq)*math.exp(rng.uniform(-.09,.09))
        for c in R.children:pert(c)
    pert(R);D=R.d(q,tt,())[0];A=R.query(q,tt,())/D;ref=np.sum(abs(A)**2,axis=1)/np.linalg.norm(A)**2
    rows=[]
    for h,hc,batches in [(4,2,32),(12,2,32),(32,2,32)]:
        errors=[];means=[];tvs=[];counts=[]
        for rep in range(batches):
            T=build(R,q,tt,(),h,hc);a=T.dense();norm=np.linalg.norm(a)**2
            if rep==0:
                val=r22.inner(T,T).real;stats['max_tree_contraction_error']=max(stats['max_tree_contraction_error'],abs(val-norm));assert abs(val-norm)<1e-9
            errors.append(np.linalg.norm(a-A)**2);means.append(a);counts.append(T.size());tvs.append(.5*abs(np.sum(abs(a)**2,axis=1)/norm-ref).sum() if norm else 1.)
        rows.append({'root_h':h,'child_h':hc,'batches':batches,'MSE':float(np.mean(errors)),'mean_operator_error':float(np.linalg.norm(np.mean(means,axis=0)-A)),'mean_TV':float(np.mean(tvs)),'max_tree_nodes':max(counts)})
    assert stats['max_alloc_sum']<4
    # Exact scalar relative second-moment obstruction for independent dimer cut proposal.
    a=.2;dimer=[{'m':m,'log_relative_second_moment':m*(2*a-math.log(math.cosh(2*a)))} for m in [1,4,16,64]]
    result={'status':'PASS_REGRESSION','seed':20261213,'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'four_site':{'N':n,'sector':q,'Z_exact':R.ztrue(q),'fixed_tables_max_log_error_below':.09,'batches':rows,**stats},'two_site':two_site(),'strang':trotter(),'dimer':dimer,'runtime_seconds':time.time()-start}
    out=Path(__file__).resolve().parent.parent/'results'/'verify_r23.json';out.write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
if __name__=='__main__':main()
