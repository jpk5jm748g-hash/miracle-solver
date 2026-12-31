"""Kinematic source model of the 2004 Parkfield earthquake from the TPV35 records. Fixed before the run: window 1-17 s, 1 Hz zero-phase filter,
relative residual of the three components together with one shift of at most 1 s per station, four folds of stations sorted by x (rank mod 4),
smoothing chosen inside the training stations only. usage: invert.py <gf dir> <case dir>"""
import sys,io,json,glob,zipfile,urllib.request,pathlib,itertools,time,numpy as np
from scipy.signal import butter,filtfilt
t0=time.time();ITS=350;GD,CASE,TAG=sys.argv[1:4];FC=float(sys.argv[4]);CX,CZ=40,16;DT=.04;NT=450;NF=2048;f=np.fft.rfftfreq(NF,DT);om=2j*np.pi*f
sta=[l.split() for l in open('stations.txt')][1:];NAME=[s[0] for s in sta];XS=np.array([float(s[3])/1e3 for s in sta])
bb,aa=butter(4,FC,fs=1/DT);H2=abs(np.polyval(bb[::-1],np.exp(-om*DT))/np.polyval(aa[::-1],np.exp(-om*DT)))**2
Tp=.5;tt=np.arange(0,2000)*1e-3*Tp/2;pul=2/Tp*np.sin(np.pi*np.minimum(tt,Tp)/Tp)**2*(tt<=Tp);PS=np.array([(pul*np.exp(-2j*np.pi*q*tt)).sum()*(tt[1]-tt[0]) for q in f])
keepf=f<2.4;area=1.*15.5/16;xc=-30+np.arange(CX)+.5;zc=(np.arange(CZ)+.5)*15.5/16;dist=np.hypot(xc[None]-0,zc[:,None]-8.1)
HW=.4;NW=10;VM=3.6;tri=np.sinc(f*HW)**2 # unit slip triangle, half width HW
def table(txt):
    r=[]
    for l in txt.splitlines():
        try:v=[float(x.replace('D','E')) for x in l.split()]
        except ValueError:continue
        if len(v)>=7:r.append(v[:7])
    return np.array(r)
def filt(t,v):
    fs=(len(t)-1)/(t[-1]-t[0]);b,a=butter(4,FC,fs=fs);return filtfilt(b,a,v,axis=0)
TS=.25;G0=np.arange(1,17.001,TS);SH=np.arange(-1,1.001,.05)
URL='https://strike.scec.org/cvws/download/';obs={}
for tag,fn in(('Ma','tpv35_parkfield_data_ma_et_al.zip'),('NGA','tpv35_parkfield_data_nga_west_2.zip')):
    z=zipfile.ZipFile(io.BytesIO(urllib.request.urlopen(URL+fn,timeout=120).read()));obs[tag]={}
    for s in NAME:
        c=[n for n in z.namelist() if s.lower() in pathlib.Path(n).name.lower()]
        if len(c)==1:
            q=table(z.read(c[0]).decode(errors='replace'));w=filt(q[:,0],q[:,[2,4,6]]);obs[tag][s]=np.stack([np.stack([np.interp(G0+d,q[:,0],w[:,k]) for k in range(3)]) for d in SH]) # shift,comp,time
def nint(x): return int(np.floor(abs(x)+.5)*(1 if x>=0 else -1))
obs['TPV35']={};used=set()
for s in sta:
    fn='body%sst%sdp000.txt'%tuple(('-%03d'%-k if k<0 else '%03d'%k) for k in(nint(float(s[2])/100),nint(float(s[3])/100)));p=pathlib.Path(CASE,fn)
    if not p.exists() or fn in used: print('no simulation for',s[0]);continue
    used.add(fn);q=np.vstack([np.zeros((1,7)),table(p.read_text())]);w=filt(q[:,0],q[:,[2,4,6]])
    if abs(w).max()>0: obs['TPV35'][s[0]]=np.stack([np.stack([np.interp(G0+d,q[:,0],w[:,k]) for k in range(3)]) for d in SH])
# responses of the cells: comp order h (x), v (z down), n (y)
R={}
for i,s in enumerate(NAME):
    r=[]
    for c in(0,2,1):
        a=np.fromfile(f'{GD}/g_{i}_{c}.bin','f4').reshape(-1,2,CZ,CX)[:NT];pad=np.concatenate([np.zeros((1,2,CZ,CX)),a]) # sample m at time m*DT
        tap=np.ones(len(pad));tap[-25:]=np.cos(np.linspace(0,np.pi/2,25))**2;r.append(np.fft.rfft(pad*tap[:,None,None,None],NF,axis=0))
    R[s]=np.where(keepf,H2/np.where(keepf,PS,1),0)[None,:,None,None,None]*np.stack(r)*area # comp,f,dir,z,x ; velocity per unit slip(rate)
def tdom(spec): # comp,f,... -> at times G0
    y=np.fft.irfft(spec,NF,axis=1);p=G0/DT;i=np.floor(p+1e-9).astype(int);a=p-i;return y[:,i]*(1-a)[None,:,None]+y[:,i+1]*a[None,:,None] if spec.ndim==3 else None
# --- check of the Green functions with the dynamic run: known slip and rupture time, one rise time
F=np.vstack([np.loadtxt(q,ndmin=2) for q in glob.glob(CASE+'/frt.txt*')]);_,ix=np.unique(np.round(F[:,[0,2]],3),axis=0,return_index=True);F=F[ix]
cx=np.floor(F[:,0]/1e3+30).astype(int);cz=np.floor(-F[:,2]/1e3/(15.5/16)).astype(int);ok=(cx>=0)&(cx<CX)&(cz>=0)&(cz<CZ)&(F[:,3]<1e4);SL=np.zeros((2,CZ,CX));RT=np.zeros((CZ,CX));CN=np.zeros((CZ,CX))
al=np.zeros((CZ,CX));np.add.at(al,(cz[(cx>=0)&(cx<CX)&(cz<CZ)],cx[(cx>=0)&(cx<CX)&(cz<CZ)]),1)
for q in(0,1): np.add.at(SL[q],(cz[ok],cx[ok]),F[ok,4+q]/1e3)
np.add.at(RT,(cz[ok],cx[ok]),F[ok,3]);np.add.at(CN,(cz[ok],cx[ok]),1);RT/=np.maximum(CN,1);SL/=np.maximum(al,1)
best=None
for rise in(.6,1.,1.4,1.8):
    st=np.exp(-om[:,None,None]*(RT[None]+rise/2))*np.sinc(f*rise/2)[:,None,None]**2
    for dg in(1,-1):
        Y={s:tdom(((R[s][:,:,0]*SL[0]+dg*R[s][:,:,1]*SL[1])*st).sum((2,3))[:,:,None])[:,:,0]*1e3 for s in obs['TPV35']}
        for sg in itertools.product((1,-1),repeat=3):
            e=[];cc=[]
            for s,y in Y.items():
                d=obs['TPV35'][s];y=y*np.array(sg)[:,None];n=np.linalg.norm(d,axis=(1,2));e.append(min(np.linalg.norm(d-y,axis=(1,2))/n));cc.append(max((d*y).sum((1,2))/n/np.linalg.norm(y)))
            r=(np.median(e),np.median(cc),rise,dg,sg)
            if best is None or r[0]<best[0]: best=r
print('GREEN CHECK against the 167 m dynamic run, uniform rise time: median residual %.3f correlation %.3f rise %.1f dip sign %d signs h,v,n %s'%best,flush=True);SG=np.array(best[4])
# --- basis: patches 2x2 cells, two rakes, NW windows
PX,PZ=CX//2,CZ//2;NP=PX*PZ;wn=np.exp(-om[:,None,None,None]*(dist/VM+HW*(1+np.arange(NW)[:,None,None]))[None])*tri[:,None,None,None] # f,w,z,x
A={}
for s in NAME:
    c=[]
    for rk in(1,-1):
        g=(R[s][:,:,0]+rk*R[s][:,:,1])/2**.5
        for w in range(NW):
            q=g*wn[None,:,w];q=q.reshape(3,len(f),PZ,2,PX,2).sum((3,5)).reshape(3,len(f),NP);c.append(tdom(q))
    A[s]=(np.concatenate(c,2)*SG[:,None,None]*1e3).astype('f4') # m/s per km slip *1e3 -> per m: see scale below
K=2*NW*NP;print('basis',K,round(time.time()-t0),flush=True) # slip unit: metres (1e3 m/km * 1e-3)
for s in A: A[s]=A[s]*1e-3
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
def nnls(M,b,x,it=ITS):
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
LAMS=[3,10,30,100];OUT={}
order=[NAME[i] for i in np.argsort(XS)];thick=[np.loadtxt(q+'.txt') for q in('near','far')]
def mu(z): return np.mean([next(r[3]*r[2]**2 for r in m if z<r[0]) for m in thick])*1e6
MUP=np.array([np.mean([mu(zc[2*z]),mu(zc[2*z+1])]) for z in range(PZ)]).repeat(PX)
def props(x):
    m=x.reshape(2,NW,NP).sum(1);ss=(m[0]+m[1])/2**.5;ds=(m[0]-m[1])/2**.5;sl=np.hypot(ss,ds);M0=float((MUP*sl*4*area*1e6).sum());return dict(M0=M0,Mw=float(2/3*(np.log10(M0)-9.1)),peak=float(sl.max()),slip=np.round(sl.reshape(PZ,PX),3).tolist())

rat={s:float(np.linalg.norm(obs['NGA'][s][len(SH)//2])/np.linalg.norm(obs['Ma'][s][len(SH)//2])) for s in NAME if s in obs['NGA'] and s in obs['Ma']}
print('ratio NGA/Ma of the filtered norms',{s:round(v,2) for s,v in rat.items() if not .5<v<2});GOOD=[s for s in order if s in rat and .5<rat[s]<2]
# relation of the two archives themselves
e=[];c=[]
for s in GOOD:
    a=obs['Ma'][s];b=obs['NGA'][s][len(SH)//2];n=np.linalg.norm(b);e.append(min(np.linalg.norm(a-b,axis=(1,2)))/n);c.append(max((a*b).sum((1,2))/np.linalg.norm(a,axis=(1,2))/n))
print('Ma against NGA with a shift of at most 1 s: median residual',round(float(np.median(e)),4),'corr',round(float(np.median(c)),4),'n',len(GOOD))
if TAG=='NGA':
    S=GOOD;FO=[[s for i,s in enumerate(S) if i%4==k] for k in range(4)];held={};L_=[]
    for k in range(4):
        TR=[s for s in S if s not in FO[k]];sc=[]
        for lam in LAMS:
            e=[]
            for j in range(3): va=TR[j::3];x,_=fit('NGA',[s for s in TR if s not in va],lam,rounds=2);e+=[v[0]**2 for v in score('NGA',va,x).values()]
            sc.append(np.mean(e))
        lam=LAMS[int(np.argmin(sc))];L_.append(lam);x,_=fit('NGA',TR,lam);held.update(score('NGA',FO[k],x))
    x,_=fit('NGA',S,float(np.exp(np.median(np.log(L_)))));print('RESULT NGA consistent stations',len(S),'lambda',L_,'held out',summ(held),'fitted',summ(score('NGA',S,x)),{k:v for k,v in props(x).items() if k!='slip'},round(time.time()-t0),flush=True)
    e=[];m=len(SH)//2
    for s in S:
        if s in obs['TPV35']: d=obs['NGA'][s];y=obs['TPV35'][s][m];e.append(min(np.linalg.norm(d-y,axis=(1,2))/np.linalg.norm(d,axis=(1,2))))
    print('  dynamic run on the same stations',round(float(np.median(e)),4),'vr',round(1-float(np.mean(np.square(e))),4),len(e))
else:
    from scipy.optimize import nnls as lh
    S=[s for s in order if s in obs['Ma']];ITS=1500;x,sh=fit('Ma',S,.03);NP2=256;fq=np.fft.rfftfreq(NP2,TS);m0=len(SH)//2
    TAU=np.r_[0,np.arange(.02,.62,.02)];AL=[.1,.15,.25,.4,.6,.8];RV=[1.7,2.5,4.];XI=.05;NTm=len(G0)
    def H(tau,al):
        k=2*np.pi*fq*tau*(1-1j*XI);return 1/(np.cos(k)+1j*al*np.sin(k)) # soft layer on rock, travel time tau, impedance ratio al
    def app(y,h): return np.fft.irfft(np.fft.rfft(y,NP2,axis=-1)*h,NP2,axis=-1)[...,:NTm]
    HH=[(t,a,H(t,a)) for t in TAU for a in(AL if t else [1.])]
    lay={s:(0.,1.,1.7) for s in S}
    def op(s,y): t,a,r=lay[s];h=H(t,a);v=H(t/r,a);return np.stack([app(y[0],h),app(y[1],v),app(y[2],h)])
    def res(d,y): return ((d-y)**2).sum()
    for rnd in range(int(sys.argv[5]) if len(sys.argv)>5 else 5):
        FL=[]
        for s in S: a=np.moveaxis(A[s],2,1).astype(float);FL.append(np.moveaxis(op(s,a),1,2).reshape(-1,K)/np.linalg.norm(obs['Ma'][s][sh[s]]))
        B=np.concatenate(FL);d=np.concatenate([obs['Ma'][s][sh[s]].ravel()/np.linalg.norm(obs['Ma'][s][sh[s]]) for s in S]);q,rr=np.linalg.qr(B);v_=q.T@d;off=d@d-v_@v_;x,rn=lh(rr,v_,maxiter=40000);J=rn**2+off
        print('ROUND',rnd,'share explained with one soft layer per station',round(1-J/len(S),4),{k:v for k,v in props(x).items() if k!='slip'},round(time.time()-t0),flush=True)
        for s in S: # best layer and shift for this source
            y=A[s]@x;best=None
            for t,a,h in HH:
                yh=app(y[[0,2]],h)
                for r in(RV if t else [1.7]):
                    Y=np.stack([yh[0],app(y[1],H(t/r,a)),yh[1]]);e=((obs['Ma'][s]-Y)**2).sum((1,2))/(obs['Ma'][s]**2).sum((1,2));i=int(e.argmin())
                    if best is None or e[i]<best[0]: best=(e[i],t,a,r,i)
            lay[s]=best[1:4];sh[s]=best[4]
        T=np.array([lay[s] for s in S]);print('  layer travel time quartiles s',np.round(np.quantile(T[:,0],[0,.25,.5,.75,1]),3),'impedance ratio',np.round(np.quantile(T[:,1],[.25,.5,.75]),2),'without layer',int((T[:,0]==0).sum()),flush=True)
    for s in S: print('LAYER',s,'tau %.2f s impedance %.2f VpVs %.1f shift %.2f'%(*lay[s],SH[sh[s]]))
    # test: layer from one horizontal component predicts the other. Source fitted without layers.
    for nm,xx in(('source without layers',fit('Ma',S,.03)[0]),('source with layers',x)):
        for fi,te in((0,2),(2,0)):
            g0=[];g1=[]
            for s in S:
                y=A[s]@xx;D=obs['Ma'][s];b0=((D[:,fi]-y[fi])**2).sum(1);i0=int(b0.argmin());best=(b0[i0],None,i0)
                for t,a,h in HH[1:]:
                    e=((D[:,fi]-app(y[fi],h))**2).sum(1)/(D[:,fi]**2).sum(1)*(D[i0,fi]**2).sum();i=int(e.argmin())
                    if e[i]<best[0]: best=(e[i],h,i)
                n=lambda i:(D[i,te]**2).sum();g0.append(1-res(D[i0,te],y[te])/n(i0));yt=y[te] if best[1] is None else app(y[te],best[1]);g1.append(1-res(D[best[2],te],yt)/n(best[2]))
            print('TRANSFER',nm,'fit',('strike','vertical','normal')[fi],'test',('strike','vertical','normal')[te],'share without layer mean %.4f median %.4f with layer mean %.4f median %.4f better at %d of %d'%(np.mean(g0),np.median(g0),np.mean(g1),np.median(g1),sum(b>a for a,b in zip(g0,g1)),len(S)),flush=True)
