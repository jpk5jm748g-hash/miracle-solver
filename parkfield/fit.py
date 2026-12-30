"""Stages 2 and 3 of the Parkfield inversion; same definitions as prep.py. Every fit starts from zero, so folds are independent.
usage: fit.py fold <tag> <k> | final <tag> | merge"""
import sys,json,time,numpy as np
t0=time.time();MODE=sys.argv[1];CX,CZ=40,16;NW=10;PX,PZ=CX//2,CZ//2;NP=PX*PZ;K=2*NW*NP;SH=np.arange(-1,1.001,.05);zc=(np.arange(CZ)+.5)*15.5/16;area=1.*15.5/16
sta=[l.split() for l in open('stations.txt')][1:];NAME=[s[0] for s in sta];XS=np.array([float(s[3])/1e3 for s in sta]);TAGS=['TPV35','Ma','NGA']
Z=np.load('prep.npz');SL=Z['SL'];A={s:Z['A_'+s] for s in NAME};obs={t:{s:Z[f'O_{t}_{s}'] for s in NAME if f'O_{t}_{s}' in Z.files} for t in TAGS}
def lap():
    rows=[];ix=np.arange(NP).reshape(PZ,PX);D=[]
    for z in range(PZ):
        for x in range(PX):
            for dz,dx in((0,1),(1,0)):
                if z+dz<PZ and x+dx<PX: r=np.zeros(NP);r[ix[z,x]]=1;r[ix[z+dz,x+dx]]=-1;D.append(r)
            if x in(0,PX-1) or z==PZ-1: r=np.zeros(NP);r[ix[z,x]]=1;D.append(r) # slip fades at the buried edges
    D=np.array(D);S=D.T@D;T=np.zeros((NW,NW))
    for w in range(NW+1):
        r=np.zeros(NW)
        if w<NW:r[w]=1
        if w>0:r[w-1]-=1
        T+=np.outer(r,r)
    return np.kron(np.eye(2),np.kron(np.eye(NW),S)+np.kron(T,np.eye(NP)))+.05*np.eye(K)
LL=lap();SC=None
def nnls(M,b,x,it=600):
    L=np.linalg.norm(M,2) if K<10 else float(np.linalg.eigvalsh(M[:1,:1])[0]) if 0 else power(M);y=x.copy();t=1.
    for _ in range(it):
        xn=np.maximum(0,y-(M@y-b)/L);tn=(1+(1+4*t*t)**.5)/2
        if ((y-xn)@(xn-x))>0: tn=1.;y=xn.copy()
        else: y=xn+(t-1)/tn*(xn-x)
        if np.linalg.norm(xn-x)<1e-7*np.linalg.norm(xn): x=xn;break
        x=xn;t=tn
    return x
def power(M):
    v=np.ones(len(M))
    for _ in range(60): v=M@v;v/=np.linalg.norm(v)
    return 1.02*v@M@v
GG={}
def gram(s):
    if s not in GG: a=A[s].reshape(-1,K);GG[s]=(a.T@a).astype("f4")
    return GG[s]
def fit(tag,S,lam,x=None,rounds=3):
    O=obs[tag];sh={s:len(SH)//2 for s in S};x=np.zeros(K,"f4") if x is None else x
    for r in range(rounds):
        M=(lam*SCALE*LL).astype("f4");b=np.zeros(K,"f4")
        for s in S: n2=(O[s][sh[s]]**2).sum();M+=gram(s)/n2;b+=A[s].reshape(-1,K).T@O[s][sh[s]].ravel()/n2
        x=nnls(M,b,x)
        for s in S: y=(A[s]@x);sh[s]=int(np.argmin(np.linalg.norm(O[s]-y,axis=(1,2))/np.linalg.norm(O[s],axis=(1,2))))
    return x,sh
def score(tag,S,x):
    r={}
    for s in S:
        d=obs[tag][s];y=A[s]@x;n=np.linalg.norm(d,axis=(1,2));e=np.linalg.norm(d-y,axis=(1,2))/n;i=e.argmin();ny=max(np.linalg.norm(y),1e-300);cc=[float(max((d[:,k]*y[k]).sum(1)/np.maximum(np.linalg.norm(d[:,k],axis=1)*np.linalg.norm(y[k]),1e-300))) for k in range(3)]
        r[s]=[float(e[i]),float(e[len(SH)//2]),float(max((d*y).sum((1,2))/n/ny)),float(ny/n[len(SH)//2])]+cc+[float(SH[i])]
    return r
def summ(r): a=np.array(list(r.values()));return dict(n=len(a),median=[round(float(q),4) for q in np.median(a,0)],vr=round(float(1-(a[:,0]**2).mean()),4),share_below_dynamic=None)
SCALE=float(np.mean([np.trace(gram(s))/(obs['Ma'][s][len(SH)//2]**2).sum() for s in NAME if s in obs['Ma']])/K)
LAMS=[.03,.1,.3,1,3,10,30];OUT={}
order=[NAME[i] for i in np.argsort(XS)];thick=[np.loadtxt(q+'.txt') for q in('near','far')]
def mu(z): return np.mean([next(r[3]*r[2]**2 for r in m if z<r[0]) for m in thick])*1e6
MUP=np.array([np.mean([mu(zc[2*z]),mu(zc[2*z+1])]) for z in range(PZ)]).repeat(PX)
def props(x):
    m=x.reshape(2,NW,NP).sum(1);ss=(m[0]+m[1])/2**.5;ds=(m[0]-m[1])/2**.5;sl=np.hypot(ss,ds);M0=float((MUP*sl*4*area*1e6).sum());return dict(M0=M0,Mw=float(2/3*(np.log10(M0)-9.1)),peak=float(sl.max()),slip=np.round(sl.reshape(PZ,PX),3).tolist())
if MODE=='merge':
    print('true slip of the dynamic run on patches',np.round((SL[0]*1e3).reshape(PZ,2,PX,2).mean((1,3)),3).tolist())
    json.dump({t:json.load(open(f'final_{t}.json')) for t in TAGS},open('parkfield.json','w'));sys.exit()
tag=sys.argv[2];S=[s for s in order if s in obs[tag]];FO=[[s for i,s in enumerate(S) if i%4==k] for k in range(4)]
if MODE=='fold':
    k=int(sys.argv[3]);TR=[s for s in S if s not in FO[k]];sc=[]
    for lam in LAMS:
        e=[]
        for j in range(3):
            va=TR[j::3];x,_=fit(tag,[s for s in TR if s not in va],lam,rounds=2);e+=[v[0]**2 for v in score(tag,va,x).values()]
        sc.append(float(np.mean(e)));print('  lambda',lam,'inner',round(sc[-1],4),round(time.time()-t0),flush=True)
    lam=LAMS[int(np.argmin(sc))];x,_=fit(tag,TR,lam);h=score(tag,FO[k],x)
    print(tag,'fold',k,'lambda',lam,'inner',np.round(sc,3).tolist(),'train',summ(score(tag,TR,x))['median'][:3],'held out',summ(h)['median'][:3],round(time.time()-t0),flush=True)
    json.dump(dict(lam=lam,inner=sc,held=h),open(f'fold_{tag}_{k}.json','w'))
if MODE=='final':
    P=[json.load(open(f'fold_{tag}_{k}.json')) for k in range(4)];lam_=[p['lam'] for p in P];held={}
    for p in P: held.update(p['held'])
    assert sorted(held)==sorted(S),'a fold is incomplete'
    lam=float(np.exp(np.median(np.log(lam_))));x,sh=fit(tag,S,lam);al_=score(tag,S,x)
    OUT[tag]=dict(lam=lam_,held=summ(held),fitted=summ(al_),model=props(x),rows_held=held,rows_fit=al_);print('RESULT',tag,'columns residual(shift<=1 s), residual(no shift), corr, amplitude, corr h v n, shift');print('  held out',summ(held));print('  all fitted',summ(al_));print('  model',{k:v for k,v in OUT[tag]['model'].items()},flush=True)
    if tag=='NGA': pass
    for u in('Ma','NGA'):
        if u!=tag: print('  same model on',u,summ(score(u,[s for s in NAME if s in obs[u]],x)))
    np.save(f'model_{tag}.npy',x)
    # reference: dynamic run on the same stations
    if tag!='TPV35':
        e=[];m=len(SH)//2
        for s in S:
            if s in obs['TPV35']: d=obs[tag][s];y=obs['TPV35'][s][m];e.append(min(np.linalg.norm(d-y,axis=(1,2))/np.linalg.norm(d,axis=(1,2))))
        print('  dynamic 167 m run on',tag,'median residual',round(float(np.median(e)),4),'vr',round(1-float(np.mean(np.square(e))),4),'n',len(e))
    json.dump(OUT[tag],open(f'final_{tag}.json','w'))
