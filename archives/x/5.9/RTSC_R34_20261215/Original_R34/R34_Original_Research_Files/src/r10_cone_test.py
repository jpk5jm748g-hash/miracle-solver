import numpy as np, math, json
from pathlib import Path
from scipy.fft import fftn,ifftn
from scipy.special import expit
from numpy.polynomial.legendre import leggauss
B=Path(__file__).resolve().parent.parent
R=json.load(open(B/'results/r09_static_screen.json'));mu=R['mu_eV'];NF=R['NF_eV_inverse']
T=.025851999786435;beta=1/T;nu=2*math.pi*T;om=.112;lam=5.2
N=16;M=5;k=2*np.pi*np.arange(N)/N
ex=-1.6*(np.cos(k)[:,None,None]+np.cos(k)[None,:,None]+np.cos(k)[None,None,:])-mu
ff=expit(-beta*ex)
L=2*M;ch=np.zeros((L,N,N,N))
x,wx=leggauss(96)
for ti,wi in zip((x+1)*beta/4,wx*beta/4):
 A=ff*np.exp(ti*ex);BB=expit(beta*ex)*np.exp(-ti*ex)
 CC=ifftn(np.conj(fftn(A))*fftn(BB)).real/N**3
 ch+=12*wi*np.cos(np.arange(L)[:,None,None,None]*nu*ti)*CC[None]
qx=2*np.pi*np.arange(4*N)/(4*N);qy=2*np.pi*np.arange(N)/N
th=lambda q,s:1+2*sum(np.exp(-.5*s*s*n*n)*np.cos(n*q) for n in range(1,max(25,math.ceil(16/s))))
H=th(qx,.4)[:,None,None]*th(qy,2.6)[None,:,None]*th(qy,2.6)[None,None,:]
K=[]
for l in range(L):
 cc=np.tile(ch[0]-ch[l],(4,1,1));K.append(lam*H*om**2/(om**2+(nu*l)**2+om**2*lam*H/NF*np.maximum(0,cc)))
results=[]
for l in range(L):
 v=K[l];mins=[]
 for i in range(N):
  for j in range(N):
   a=(i-j)%(4*N);b=(i+j)%(4*N)
   w=v[a]+v[b]-v[(a+2*N)%(4*N)]-v[(b+2*N)%(4*N)]
   mins.append(w.min())
 mn=min(mins);results.append({"bosonic_transfer":l,"min_reflection_projection_kernel":float(mn),"negative_pairs":int(sum(m<0 for m in mins))});print(l,mn,sum(m<0 for m in mins))
(B/"results/r10_cone_obstruction.json").write_text(json.dumps({"scope":"N16 electronic grid; reflection and half-translation odd projection; screened spatial Matsubara kernels","rows":results},indent=2))
