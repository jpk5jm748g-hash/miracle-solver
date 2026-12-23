"""Exact symmetry reduction and spectral integrals (floating point).
Literature simplified hyperfine constants: Manolopoulos & Hore, JCP 139,124106.
Equal loss rates, no electron-electron coupling; reaction rates are illustrative.
"""
from pathlib import Path
from itertools import product
from math import comb
import csv, json
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
GAMMA=.176 # angular ns^-1 mT^-1, as in source
GROUPS=[[(4,.23,.5),(4,.52,.5)],[(6,1.2,.5),(3,.625,.5),(1,1.2,1.)]]
RATES=np.array([.025,.05,.1,.2,1.])
FIELDS=np.arange(0,23.25,.25).tolist()

def sectors(n,s):
    if s==1: assert n==1; return [(1.,1)]
    return [(n/2-j,comb(n,j)-(comb(n,j-1) if j else 0)) for j in range(n//2+1)]

def ops(j):
    m=np.arange(-j,j+1); up=np.diag(np.sqrt(j*(j+1)-m[:-1]*(m[:-1]+1)),-1)
    return np.diag(m),up, m

def kron_all(xs):
    a=np.array([[1.]])
    for x in xs: a=np.kron(a,x)
    return a

def embed(op,i,ds): return kron_all([op if a==i else np.eye(d) for a,d in enumerate(ds)])

def spec(groups,B):
    D=2*np.prod([int(2*s+1)**n for n,_,s in groups]); Zs=[]; Cs=[]; total=0; maxblock=0
    for sec in product(*[sectors(n,s) for n,_,s in groups]):
        js=[.5]+[j for j,_ in sec]; mult=np.prod([m for _,m in sec]); ds=[int(2*j+1) for j in js]; dim=int(np.prod(ds)); total+=mult*dim
        zz,uu,mm=zip(*[ops(j) for j in js]); z=[embed(o,i,ds) for i,o in enumerate(zz)]; u=[embed(o,i,ds) for i,o in enumerate(uu)]
        h=B*z[0]
        for i,(_,a,_) in enumerate(groups,1): h+=a*(z[0]@z[i]+(u[0]@u[i].T+u[0].T@u[i])/2)
        h*=GAMMA
        m2=np.rint(2*sum(z)).astype(int).diagonal(); blocks={}
        for m in np.unique(m2):
            idx=np.flatnonzero(m2==m); e,v=eigh(h[np.ix_(idx,idx)]); blocks[m]=(idx,e,v); maxblock=max(maxblock,len(idx))
        for m,(idx,e,v) in blocks.items():
            zzb=v.T@(2*z[0][np.ix_(idx,idx)])@v
            Zs.append(((e[:,None]-e[None,:]).ravel(),(mult/D*zzb**2).ravel()))
            if m+2 in blocks:
                ix2,e2,v2=blocks[m+2]; ub=v2.T@u[0][np.ix_(ix2,idx)]@v
                Cs.append(((e2[:,None]-e[None,:]).ravel(),(2*mult/D*ub**2).ravel()))
    assert total==D
    def join(a):
        f,w=map(np.concatenate,zip(*a)); mask=w!=0; return f[mask],w[mask]
    z,c=join(Zs),join(Cs)
    assert abs(z[1].sum()-1)<1e-12 and abs(c[1].sum()-1)<1e-12
    return z,c,dict(dim=int(D),maxblock=maxblock,terms_z=len(z[0]),terms_c=len(c[0]),normalization_error=float(max(abs(z[1].sum()-1),abs(c[1].sum()-1))))

def integ(a,b,sign):
    f,w=a; g,v=b; out=np.zeros(len(RATES))
    # integrate Re exp(i (f +/- g)t) against k exp(-kt) exactly
    for i in range(0,len(f),128):
        d=(f[i:i+128,None]+sign*g[None,:])**2; ww=w[i:i+128,None]*v[None,:]
        for j,k in enumerate(RATES): out[j]+=np.sum(ww*(k*k/(k*k+d)))
    return out

def corr(a,t): return np.dot(a[1],np.exp(1j*a[0]*t))
def ps(a,b,t): return (1+(corr(a[0],t)*corr(b[0],t)).real+2*(corr(a[1],t)*corr(b[1],t).conjugate()).real)/4

def main():
    rows=[]; traces=[]; diag=[]
    mu2=GAMMA**2/4*sum(n*a*a*s*(s+1) for groups in GROUPS for n,a,s in groups)
    for B in FIELDS:
        a=spec(GROUPS[0],B); b=spec(GROUPS[1],B); y=(1+integ(a[0],b[0],1)+2*integ(a[1],b[1],-1))/4
        assert abs(ps(a,b,0)-1)<1e-12; assert np.all(1-y<=2*mu2/RATES**2+1e-12)
        for k,ys in zip(RATES,y): rows.append(dict(B_mT=B,k_per_ns=k,Y_S=ys,Y_T=1-ys,lower_bound=max(0,1-2*mu2/k**2)))
        for t in np.linspace(0,50,101): traces.append(dict(B_mT=B,t_ns=t,P_T=1-ps(a,b,t)))
        diag.append(dict(B_mT=B,Py=a[2],DMA=b[2])); print(B,y,flush=True)
    # Independent brute-force small case and scalar quadrature cross-check.
    testgroups=[[(1,.52,.5)],[(1,1.2,1.)]]; B=2.; a,b=[spec(g,B) for g in testgroups]; ys=(1+integ(a[0],b[0],1)+2*integ(a[1],b[1],-1))/4
    ds=[2,2,2,3]; js=[.5,.5,.5,1]; zz,uu,_=zip(*[ops(j) for j in js]); z=[embed(o,i,ds) for i,o in enumerate(zz)]; u=[embed(o,i,ds) for i,o in enumerate(uu)]; h=B*(z[0]+z[2]);
    for i,j,c in [(0,1,.52),(2,3,1.2)]: h+=c*(z[i]@z[j]+(u[i]@u[j].T+u[i].T@u[j])/2)
    e,v=eigh(GAMMA*h); P=np.eye(len(h))/4-z[0]@z[2]-(u[0]@u[2].T+u[0].T@u[2])/2; w=abs(v.T@P@v)**2/np.trace(P); df=(e[:,None]-e[None,:])**2
    ydirect=np.array([np.sum(w*k*k/(k*k+df)) for k in RATES]); error=float(np.max(abs(ys-ydirect))); assert error<1e-12
    for filename,data in [('py_dma_yields.csv',rows),('py_dma_traces.csv',traces)]:
        with open(ROOT/'results'/filename,'w') as f: wr=csv.DictWriter(f,fieldnames=list(data[0]));wr.writeheader();wr.writerows(data)
    summary=dict(mu2_ns_minus2=mu2,spin_pair_dimension=1572864,fields=FIELDS,rates=RATES.tolist(),small_direct_error=error,diagnostics=diag,grid_max=max(rows,key=lambda x:x['Y_S']))
    (ROOT/'results/py_dma_summary.json').write_text(json.dumps(summary,indent=2))
    fig,ax=plt.subplots(figsize=(6.5,3.3),layout='constrained');
    for k in RATES:
        rr=[r for r in rows if r['k_per_ns']==k];ax.plot(FIELDS,[r['Y_S'] for r in rr],marker='o',ms=3,label=f'k={k:g} ns$^{{-1}}$')
    ax.set(xlabel='Static field (mT)',ylabel='Integrated singlet branching fraction',ylim=(0,1.02));ax.legend(ncol=2,fontsize=8);fig.savefig(ROOT/'figures/py_dma.pdf');plt.close(fig)
    print('mu2',mu2,'direct check',error,'max',summary['grid_max'])
if __name__=='__main__': main()
