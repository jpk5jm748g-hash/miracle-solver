"""Kinematic source model of the 2004 Parkfield earthquake from the TPV35 records. Fixed before the run: window 1-17 s, 1 Hz zero-phase filter,
relative residual of the three components together with one shift of at most 1 s per station, four folds of stations sorted by x (rank mod 4),
smoothing chosen inside the training stations only. Stage 1 of 3: records, Green check, basis. usage: prep.py <gf dir> <case dir> -> prep.npz"""
import sys,io,json,glob,zipfile,urllib.request,pathlib,itertools,time,numpy as np
from scipy.signal import butter,filtfilt
t0=time.time();GD,CASE=sys.argv[1:3];CX,CZ=40,16;DT=.04;NT=450;NF=2048;f=np.fft.rfftfreq(NF,DT);om=2j*np.pi*f
sta=[l.split() for l in open('stations.txt')][1:];NAME=[s[0] for s in sta];XS=np.array([float(s[3])/1e3 for s in sta])
bb,aa=butter(4,1.,fs=1/DT);H2=abs(np.polyval(bb[::-1],np.exp(-om*DT))/np.polyval(aa[::-1],np.exp(-om*DT)))**2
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
    fs=(len(t)-1)/(t[-1]-t[0]);b,a=butter(4,1.,fs=fs);return filtfilt(b,a,v,axis=0)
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
np.savez('prep.npz',SL=SL,**{'A_'+s:A[s] for s in A},**{f'O_{t}_{s}':obs[t][s] for t in obs for s in obs[t]})
print('saved',round(time.time()-t0),flush=True)
