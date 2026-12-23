#!/usr/bin/env python3
"""V9 direct global efficiency enclosure over all V8 discrete emitters, continuous bias and robust gap.
Bounds use V8 interval optical quadrature (including analytic k tail), exact rational
geometry, and outward-rounded binary64 arithmetic with mpmath.iv exp/log.
The independent interval bound P/Q is tightened via a signed fractional-objective test.
All material and support assumptions are those of V8, not measured device data.
"""
import numpy as np, json, math, sys, time
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
import certify_tpv_v8 as o
from certify_qs_v4 import D,U,pair,add,sub,mul,neg
ROOT=Path(__file__).resolve().parent
iv.dps=40
# Reuse the unchanged geometry definitions, without running its old output-writing section.
ns={'__file__':str(ROOT/'integrate_tpv_support_v8.py')}
exec(compile((ROOT/'integrate_tpv_support_v8.py').read_text().split('# For all P_rad20')[0], 'v8_geometry_definitions','exec'),ns)
box,fscale,candidate=ns['box'],ns['fscale'],ns['candidate']
# Use exact rational-to-float outward bounds; no exactness assigned to the display numbers.
def fp(a):
    z=float(a);return float(D(z)),float(U(z))
def aspair(items):
    z=np.array([fp(a) for a in items]);return z[:,0],z[:,1]
def geom(N):
    vals=[]; witnesses=[];step=F(30,N)
    for i in range(N):
        a=F(10)+i*step;b=a+step;g=box(a,b)
        if g['bl']>ns['db'] or g['lu']<ns['lmin'] or g['fl']/(4*ns['w']**2)>ns['sigma'] or 1-g['fb']>ns['cap']:continue
        fa,sa=fscale(a);fb,sb=fscale(b)
        leaklo=4*ns['w']**2*ns['kap']*ns['dt']/(g['lu']*g['Pb']**2)
        vals.append((a,b,fa,fb,sb,sa,leaklo))
        w=candidate((a+b)/2)
        if w: witnesses.append(w)
    # endpoint witness also
    for x in [F(10),F(40)]:
        w=candidate(x)
        if w:witnesses.append(w)
    arr=np.array([[fp(y)[0 if j in [0,2,4,6] else 1] for j,y in enumerate(row)] for row in vals])
    wr=np.array([[float(w[k]) for k in ['x','scale','active_fraction','leak_W_m2']] for w in witnesses])
    return arr,witnesses,wr

def bcast(p):return p[0][None,:],p[1][None,:]
def isum(a):
    # Every row is a sum of interval terms; apply conservative reduction error to signed terms.
    N=a[0].shape[1];eps=(N+8)*np.finfo(float).eps
    m=U(np.sum(np.maximum(np.abs(a[0]),np.abs(a[1])),axis=1)/(1-eps))
    err=U(m*eps+(N+8)*np.nextafter(0.,1.));return D(np.sum(a[0],axis=1)-err),U(np.sum(a[1],axis=1)+err)
def cold_prep(dat):
    xs,E,de,*_=dat
    ee=np.array([pair(iv.exp(t/(o.kbe*o.TC))) for t in xs]);hot=np.array([pair(1/(iv.exp(t/(o.kbe*o.TH))-1)) for t in xs]);return (ee[:-1,0],ee[1:,1]),(hot[1:,0],hot[:-1,1])
def vprep(vs):
    ep=np.array([pair(iv.exp(-iv.mpf(float(t))/(o.kbe*o.TC))) for t in vs]);nr=np.array([pair(o.J0*(iv.exp(iv.mpf(float(t))/(o.nide*o.kbe*o.TC))-1)) for t in vs]);return ep,nr

def build(dat,W,ee,hot,vs,ep,nr,point=False):
    # Each interval is a rectangle in E,V. For point=True, both V endpoints equal.
    lo=vs if point else vs[:-1];hi=vs if point else vs[1:];
    qlo=ep[:,0] if point else ep[1:,0];qhi=ep[:,1] if point else ep[:-1,1];
    nlo=nr[:,0] if point else nr[:-1,0];nhi=nr[:,1] if point else nr[1:,1];
    den=sub(mul((qlo[:,None],qhi[:,None]),bcast(ee)),(1.,1.));assert np.all(den[0]>0)
    cold=(D(1/den[1]),U(1/den[0]));diff=sub(bcast(hot),cold)
    base=mul(mul(W,dat[2]),pair(o.C));z=mul(bcast(base),diff)
    J=isum(z);Q=isum(mul(z,bcast(dat[1])));nrV=mul((lo,hi),(np.maximum(0,nlo),np.maximum(0,nhi)));nrV=(np.maximum(0,nrV[0]),nrV[1]);
    return z,J,Q,nrV,(lo,hi)

def witness(J,Q,nr,V,witnesses,wr):
    # independent interval at each exact binary64 witness voltage; exact rational geometry evaluated below.
    p=mul(V,J);pL=D(D(p[0][:,None]*wr[None,:,1])-U(nr[1][:,None]*wr[None,:,2])-500)
    qU=U(Q[1][:,None]*wr[None,:,1]+wr[None,:,3]);rat=np.where((pL>0)&(qU>0),pL/qU,-np.inf)
    i,j=np.unravel_index(np.argmax(rat),rat.shape);w=witnesses[j];v=V[0][i]
    s=pair(o.I(w['scale'].numerator)/w['scale'].denominator);f=pair(o.I(w['active_fraction'].numerator)/w['active_fraction'].denominator);l=pair(o.I(w['leak_W_m2'].numerator)/w['leak_W_m2'].denominator)
    PP=sub(sub(mul(s,(p[0][i],p[1][i])),mul(f,(nr[0][i],nr[1][i]))),(500.,500.));QQ=add(mul(s,(Q[0][i],Q[1][i])),l)
    assert PP[0]>0 and QQ[0]>0
    eta=(float(D(PP[0]/QQ[1])),float(U(PP[1]/QQ[0])))
    return dict(eta=eta,power_W_m2=list(map(float,PP)),heat_W_m2=list(map(float,QQ)),voltage_V=float(v),geometry={k:float(val) for k,val in w.items()})

def upper_residual(eta,z,V,nr,energy,G):
    # eta is an exact binary64 test number. For any positive-power feasible design Q>0.
    # P-eta Q=s*integral[(V-eta E)*(nh-nc)]-f*VJnr-aux-eta*leak.
    coef=sub((V[0][:,None],V[1][:,None]),mul((eta,eta),bcast(energy)))
    a=isum(mul(coef,z))[1]
    # G columns: xlo,xhi,flo,fhi,slo,shi,leaklo.
    ma=U(np.where(a[:,None]>=0,a[:,None]*G[None,:,5],a[:,None]*G[None,:,4]));
    term=sub(sub(sub((ma,ma),mul((nr[0][:,None],nr[0][:,None]),(G[None,:,2],G[None,:,2]))),(500.,500.)),mul((eta,eta),(G[None,:,6],G[None,:,6])))[1]
    return float(np.max(term))

def run(ne=2048,nu=2048,nv=340,ng=1500):
    dat=o.setup(ne,nu);ee,hot=cold_prep(dat);G,ws,wr=geom(ng)
    # Candidate upper tail excluded only after checking Jrad-Jnr<0 for every emitter at V=.349.
    vcut=.349;vs=np.linspace(0,vcut,nv+1);ep,nr=vprep(vs);vm=np.linspace(.12,.30,181);em,nm=vprep(vm)
    rows=[]
    for p in ['.40','.45','.50']:
      for g in ['.03','.06','.10']:
        start=time.time();W,tail=o.spectrum(dat,p,g)
        z,J,Q,nrv,V=build(dat,W,ee,hot,vs,ep,nr)
        zz,j,q,nrpoint,Vpoint=build(dat,W,ee,hot,np.array([vcut]),ep[-1:],nr[-1:],True)
        assert j[1][0]<nr[-1,0],(p,g,j,nr[-1]);tailcurrent=float(j[1][0]-nr[-1,0]);del zz
        zz,j,q,nrpoint,Vpoint=build(dat,W,ee,hot,vm,em,nm,True);w=witness(j,q,nrpoint,Vpoint,ws,wr);del zz
        l=0.;u=.7
        for _ in range(15):
            m=(l+u)/2;res=upper_residual(m,z,V,nrv,dat[1],G)
            if res<0:u=m
            else:l=m
        res=upper_residual(u,z,V,nrv,dat[1],G);assert res<0 and w['eta'][0]<=u
        row=dict(plasma_eV=p,damping_eV=g,efficiency_lower=w['eta'][0],efficiency_upper=u,upper_test_residual_W_m2=res,cutoff_current_difference_upper=tailcurrent,witness=w,elapsed_s=time.time()-start)
        print(json.dumps(row),flush=True);rows.append(row);del z
    winner=max(rows,key=lambda r:r['efficiency_lower']);out=dict(scope='V8 declared nine-emitter QS model, continuous voltage and reduced robust geometry; no real material uncertainty. Arithmetic hypotheses as V8.',energy_bins=ne+2,transverse_bins=nu,voltage_cells=nv,geometry_cells=ng,voltage_cutoff=vcut,rows=rows,global_efficiency=[winner['efficiency_lower'],max(r['efficiency_upper'] for r in rows)],winner=[winner['plasma_eV'],winner['damping_eV']],winner_separated=winner['efficiency_lower']>max(r['efficiency_upper'] for r in rows if r is not winner))
    (ROOT/'efficiency_v9.json').write_text(json.dumps(out,indent=2)+'\n');print('FINAL',json.dumps(out['global_efficiency']),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
